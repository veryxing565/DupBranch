"""Reversible reporting policy. Never re-score a genome, split or branch."""

EVENT_EXTRA = "label_without_prior basis_without_prior prior_eligible prior_applied"
LINK_EXTRA = ("event_type_without_prior candidate_without_prior evidence_without_prior "
              "prior_eligible prior_applied")
PRIOR = "wgd_prior_only"


def eligible(event):
    from .position import NA
    return (str(event["known_wgd"]) == "1"
            and event.get("label_without_prior", event["label"]) == NA
            and event.get("basis_without_prior", event["basis"]) == "no_diagnostic_position")


def event_view(event, mode):
    raw = event.get("label_without_prior", event["label"])
    basis = event.get("basis_without_prior", event["basis"])
    can = eligible(event)
    use = can and mode == "on"
    return dict(event, label="wgd" if use else raw, basis=PRIOR if use else basis,
                label_without_prior=raw, basis_without_prior=basis,
                prior_eligible=int(can), prior_applied=int(use))


def link_view(link, can, mode):
    """Only an untyped event can be filled. A discordant member cannot be rescued."""
    raw = {k: link.get(k + "_without_prior", link[k])
           for k in ("event_type", "candidate", "evidence")}
    use = can and mode == "on"
    row = dict(link, **raw, prior_eligible=int(can), prior_applied=int(use))
    row.update({k + "_without_prior": v for k, v in raw.items()})
    if use:
        row.update(event_type="wgd", candidate="wgd", evidence=PRIOR)
    return row


def gene_view(links):
    from .position import NA
    raw = {x["candidate_without_prior"] for x in links} - {NA}
    count = sum(int(x["prior_applied"]) for x in links)
    status = ("both" if "wgd" in raw else "prior_only") if count else (
              "evidence" if "wgd" in raw else "none")
    return [";".join(sorted(raw)), count, status]
