"""Read and reconcile the inputs to a DupBranch run."""

from __future__ import annotations

import csv
import gzip
import math
import re
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote


NEWICK_TOKEN = re.compile(r"\s+|\[[^\]]*\]|'(?:[^']|'')*'|[(),:;]|[^()\[\],:;'\s]+")
EMPTY_SEQUENCE = {"", "-", ".", "na", "none", "unplaced", "unlocalized", "unknown"}
GFF_SUFFIXES = (".longest.gff3", ".gff3", ".gff", ".longest.gff3.gz", ".gff3.gz", ".gff.gz")
@dataclass(slots=True)
class Tree:
    root: str
    parent: dict[str, str]
    children: dict[str, tuple[str, ...]]
    leaves: dict[str, frozenset[str]]
    lengths: dict[str, float]


@dataclass(slots=True)
class _NewickNode:
    name: str
    children: tuple[_NewickNode, ...] = ()
    length: float | None = None


def _newick(source: str) -> _NewickNode:
    """Parse the single Newick tree into nodes without recursive descent."""
    def tokens():
        end = 0
        for match in NEWICK_TOKEN.finditer(source):
            if end != match.start():
                raise ValueError(f"Invalid Newick token near {source[end:end + 30]!r}")
            end = match.end()
            token = match.group()
            if not (token.isspace() or token.startswith("[")):
                yield token
        if end != len(source):
            raise ValueError(f"Invalid Newick suffix near {source[end:end + 30]!r}")

    stream = iter(tokens())
    token = next(stream, None)
    levels: list[list[_NewickNode]] = [[]]
    while token is not None:
        if token == "(":
            levels.append([])
            token = next(stream, None)
            continue
        children = ()
        if token == ")":
            if len(levels) < 2 or len(levels[-1]) < 2:
                raise ValueError("Newick internal node must have at least two children")
            children = tuple(levels.pop())
            token = next(stream, None)
        label = ""
        if token is not None and token not in "(),:;":
            label = token[1:-1].replace("''", "'") if token.startswith("'") else token
            token = next(stream, None)
        if not (children or label):
            raise ValueError("Newick leaf label is missing")
        length = None
        if token == ":":
            length = float(next(stream, "nan"))
            if not math.isfinite(length):
                raise ValueError("Non-finite Newick branch length")
            token = next(stream, None)
        levels[-1].append(_NewickNode(label, children, length))
        if token == "," and len(levels) > 1:
            token = next(stream, None)
            if token in (None, ")", ",", ";"):
                raise ValueError("Newick child is missing after comma")
        elif token == ")":
            continue
        elif token == ";" and len(levels) == 1 and len(levels[0]) == 1:
            if next(stream, None) is not None:
                raise ValueError("Expected one Newick tree per record")
            return levels[0][0]
        else:
            raise ValueError(f"Unexpected Newick delimiter {token!r}")
    raise ValueError("Incomplete Newick tree")


def _text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open(encoding="utf-8-sig", newline="")


def _rows(path: Path, *required: str):
    with _text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        for row in reader:
            if None in row or any(row[name] is None for name in required):
                raise ValueError(f"{path} line {reader.line_num}: malformed table row")
            yield row


def read_species_tree(path: Path) -> Tree:
    with _text(path) as handle:
        root = _newick(handle.read())
    # OrthoFinder node identifiers must match the duplication table.
    reserved = set()
    stack = [root]
    while stack:
        node = stack.pop()
        if node.name and node.name in reserved:
            raise ValueError(f"{path}: duplicated species tree node {node.name!r}")
        if node.name:
            reserved.add(node.name)
        stack.extend(node.children)
    order = [root]
    for node in order:
        if not node.name:
            raise ValueError("Missing internal node name. Use SpeciesTree_rooted_node_labels.txt")
        order.extend(node.children)
    parent, children, leaves, lengths = {}, {}, {}, {}
    for node in reversed(order):
        children[node.name] = tuple(child.name for child in node.children)
        for child in node.children:
            parent[child.name] = node.name
        if node.length is not None:
            lengths[node.name] = node.length
        leaves[node.name] = (
            frozenset().union(*(leaves[child.name] for child in node.children))
            if node.children else frozenset((node.name,))
        )
    return Tree(root.name, parent, children, leaves, lengths)


def _attrs(text: str):
    attrs = {}
    for entry in text.split(";"):
        if "=" in entry:
            key, _, value = entry.partition("=")
            attrs[key] = value.strip()
    return attrs


def _attr_list(value: str):
    return tuple(unquote(item) for item in value.split(",") if item)


def _list(value: str):
    return tuple(item.strip() for item in (value or "").split(",") if item.strip())


def _resolved_parts(root: _NewickNode):
    """Return each named split as adjacent intervals in a leaf ordering."""
    leaves = []
    spans = {}
    parts = {}
    stack = [(root, False)]
    while stack:
        node, visited = stack.pop()
        if not node.children:
            spans[id(node)] = (len(leaves), len(leaves) + 1)
            leaves.append(node.name)
        elif not visited:
            stack.append((node, True))
            stack.extend((child, False) for child in reversed(node.children))
        else:
            sections = tuple(spans.pop(id(child)) for child in node.children)
            spans[id(node)] = (sections[0][0], sections[-1][1])
            if node.name:
                if node.name in parts:
                    raise ValueError(f"Duplicated gene tree node {node.name}")
                parts[node.name] = sections
    return leaves, parts


def _compare_parts(parts, node, a, b):
    leaves, by_node = parts
    sections = by_node.get(node)
    if sections is None:
        return "missing_gene_node"
    if len(sections) != 2:
        return "copy_sets_disagree"
    first, second = (set(leaves[start:end]) for start, end in sections)
    aa, bb = set(a), set(b)
    if (aa == first and bb == second) or (aa == second and bb == first):
        return "matched"
    return "copy_sets_disagree"


