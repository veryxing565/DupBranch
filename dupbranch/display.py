"""Topology-only species tree, labeled with unchanged OrthoFinder identifiers."""
from collections import defaultdict
from html import escape
from .catalog import opened, NAME
from .newick import read_species_tree
from .orthofinder import tree_file


def get_tree(path):
    if (path.is_file() and path.suffix=='.sqlite') or (path/NAME).exists():
        with opened(path) as (_,info):
            children=defaultdict(list)
            descendants=set()
            for x in info['branches']:
                children[x['parent_node']].append(x['child_node'])
                descendants.add(x['child_node'])
            root,=set(children)-descendants
            return root,dict(children)
    tree=read_species_tree(tree_file(path))
    return tree.root,tree.children


def render(root,ch):
    order=[root]
    depth={root:0}
    for n in order:
        for c in ch.get(n,()):
            depth[c]=depth[n]+1
            order.append(c)
    tips=[]
    def visit(n):
        if not ch.get(n):tips.append(n)
        for c in ch.get(n,()):visit(c)
    visit(root)
    internal=[n for n in order if ch.get(n)]
    half={n:len(n)*5.1+3 for n in internal}
    pad=max(half.values())
    x={n:16+pad+(2*pad+40)*depth[n] for n in order}
    end=max(x.values())
    width=int(end+35+max(len(s)for s in tips)*10.1)
    h=22+len(tips)*31
    y={n:26+i*31 for i,n in enumerate(tips)}
    for n in reversed(internal):
        cs=ch[n]
        y[n]=round((y[cs[0]]+y[cs[-1]])/2,2)
    svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{h}" viewBox="0 0 {width} {h}">',
         '<rect width="100%" height="100%" fill="white"/>',
         '<g stroke="black" stroke-width="1.5" fill="none" stroke-linecap="square">']
    def line(a,b,c,d):
        svg.append(f'<path d="M{a:.2f} {b:.2f} L{c:.2f} {d:.2f}"/>')
    for n in internal:
        hinge=x[n]+pad+14
        cs=ch[n]
        line(x[n]+half[n],y[n],hinge,y[n])
        line(hinge,y[cs[0]],hinge,y[cs[-1]])
        for c in cs:line(hinge,y[c],x[c]-half[c] if ch.get(c) else end,y[c])
    svg.append('</g>')
    svg.append('<g fill="black" font-family="DejaVu Sans, Arial, sans-serif">')
    for n in internal:
        svg.append(f'<text x="{x[n]:.2f}" y="{y[n]+5:.2f}" font-size="15" text-anchor="middle">{escape(n)}</text>')
    for n in tips:
        svg.append(f'<text x="{end+9:.2f}" y="{y[n]+5:.2f}" font-size="16">{escape(n)}</text>')
    return '\n'.join(svg+['</g>','</svg>',''])


def show(a):
    root,ch=get_tree(a.source)
    if a.node:
        if not ch.get(a.node):raise ValueError(f'Unknown internal node {a.node}')
        root=a.node
    if a.out:
        if a.out.suffix.lower()!='.svg':raise ValueError('Choose an .svg output path')
        image=render(root,ch)
        a.out.parent.mkdir(parents=True,exist_ok=True)
        with a.out.open('x',encoding='utf-8')as f:f.write(image)
        print(f"Saved tree rooted at {root} to {a.out}")
        return
    def visit(n,prefix):
        cs=ch.get(n,())
        for i,c in enumerate(cs):
            last=i==len(cs)-1
            print(prefix+('\\-- 'if last else '|-- ')+c)
            visit(c,prefix+('    'if last else '|   '))
    print(root)
    visit(root,'')
