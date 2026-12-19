"""Выравнивание MUSCLE, расчёт MEGA-CC и оформление дерева 16S рРНК."""

import argparse
import collections
import copy
import json
from pathlib import Path
import subprocess

from Bio import AlignIO, Phylo, SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "phylogeny"


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")


def align(muscle):
    registry = load_json(ROOT / "metadata/registry.json")
    records, labels = [], {}
    for row in registry:
        if not row["representative"]:
            continue
        ident = f"T{row['number']:02d}"
        records.append(SeqRecord(Seq(row["representative"]["sequence"]), id=ident, description=""))
        labels[ident] = dict(original_label=row["label"], name=row["requested_name"].replace("Rhodococcus sp ", "Rhodococcus sp. "),
                             ncbi_species=row["ncbi_species"], accession=row["representative"]["accession"], outgroup=False)
    outgroup = SeqIO.read(OUT / "inputs/outgroup_AF430019.1.gb", "genbank")
    source = next(feature for feature in outgroup.features if feature.type == "source").qualifiers
    assert outgroup.id == "AF430019.1" and source["strain"] == ["DSM 43757"]
    records.append(SeqRecord(outgroup.seq, id="OUTGROUP", description=""))
    labels["OUTGROUP"] = dict(name="Nocardia asteroides DSM 43757", accession=outgroup.id, outgroup=True,
                              lpsn="https://lpsn.dsmz.de/species/nocardia-asteroides",
                              source="https://www.ncbi.nlm.nih.gov/nuccore/AF430019.1")
    write_json(OUT / "inputs/taxon_labels.json", labels)
    SeqIO.write(records, OUT / "inputs/30_sequences_unaligned.fasta", "fasta")
    SeqIO.write([records[-1]], OUT / "inputs/outgroup.fasta", "fasta")
    command = [str(muscle), "-in", "inputs/30_sequences_unaligned.fasta", "-out", "alignment/30_sequences_full.fasta",
               "-maxiters", "16", "-log", "alignment/muscle.log"]
    subprocess.run(command, cwd=OUT, check=True)
    alignment = AlignIO.read(OUT / "alignment/30_sequences_full.fasta", "fasta")
    assert len(alignment) == 30
    lookup = {record.id: str(record.seq) for record in alignment}
    assert all(lookup[record.id].replace("-", "") == str(record.seq) for record in records)
    start = max(next(i for i, base in enumerate(str(record.seq)) if base != "-") for record in alignment)
    stop = min(max(i for i, base in enumerate(str(record.seq)) if base != "-") + 1 for record in alignment)
    trimmed = sorted(list(alignment[:, start:stop]), key=lambda record: list(labels).index(record.id))
    SeqIO.write(trimmed, OUT / "alignment/30_sequences_trimmed.fasta", "fasta")
    with (OUT / "alignment/30_sequences_trimmed.meg").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("#MEGA\n!Title Rhodococcus 16S rRNA with Nocardia asteroides outgroup;\n!Format DataType=DNA Indel=- Missing=?;\n\n")
        for record in trimmed:
            handle.write("#" + record.id + "\n" + str(record.seq) + "\n\n")
    positions = [i for i in range(len(trimmed[0])) if all(str(record.seq)[i] in "ACGT" for record in trimmed)]
    columns = [collections.Counter(str(record.seq)[i] for record in trimmed) for i in positions]
    groups = collections.defaultdict(list)
    for record in trimmed:
        if record.id != "OUTGROUP":
            groups["".join(str(record.seq)[i] for i in positions)].append(record.id)
    stats = dict(taxa=30, ingroup=29, outgroup=outgroup.id, raw_alignment_columns=alignment.get_alignment_length(),
                 trim_start_1based=start + 1, trim_end_1based_inclusive=stop, trimmed_alignment_columns=len(trimmed[0]),
                 complete_deletion_sites=len(positions), excluded_internal_gap_columns=len(trimmed[0]) - len(positions),
                 variable_sites=sum(len(column) > 1 for column in columns),
                 parsimony_informative_sites=sum(sum(count >= 2 for count in column.values()) >= 2 for column in columns),
                 unique_ingroup_sequences=len(groups), analysis_columns_1based_in_trimmed=[i + 1 for i in positions])
    write_json(OUT / "alignment/alignment_stats.json", stats)
    write_json(OUT / "alignment/identical_sequences.json",
               [dict(taxa=ids, names=[labels[ident]["name"] for ident in ids]) for ids in groups.values() if len(ids) > 1])


def infer(megacc):
    command = [str(megacc), "-a", "settings/ml_TN93_G_bootstrap1000.mao", "-d", "alignment/30_sequences_trimmed.meg",
               "-g", "settings/outgroup.txt", "-o", "results/ML_TN93_G_1000"]
    with (OUT / "results/megacc_console.log").open("w", encoding="utf-8") as handle:
        subprocess.run(command, cwd=OUT, stdout=handle, stderr=subprocess.STDOUT, check=True)


def rooted(tree):
    tree = copy.deepcopy(tree)
    # Bootstrap supports belong to unrooted bipartitions, not to node objects.
    all_names = frozenset(tip.name for tip in tree.get_terminals())
    def split_key(names):
        names = frozenset(names)
        other = all_names - names
        return min(tuple(sorted(names)), tuple(sorted(other)))
    supports = {split_key(tip.name for tip in clade.get_terminals()): clade.confidence
                for clade in tree.get_nonterminals() if clade.confidence is not None}
    outgroup = next(tip for tip in tree.get_terminals() if tip.name == "OUTGROUP")
    half_edge = (outgroup.branch_length or 0.0) / 2
    distances = {(a.name, b.name): tree.distance(a, b) for i, a in enumerate(tree.get_terminals())
                 for b in tree.get_terminals()[i + 1:]}
    tree.root_with_outgroup(outgroup)
    ingroup = next(child for child in tree.root.clades if child is not outgroup)
    outgroup.branch_length = half_edge
    ingroup.branch_length = (ingroup.branch_length or 0.0) - half_edge
    assert ingroup.branch_length >= -1e-12
    assert all(abs(tree.distance(a, b) - value) < 1e-9 for (a, b), value in distances.items())
    for clade in tree.get_nonterminals():
        clade.confidence = supports.get(split_key(tip.name for tip in clade.get_terminals()))
    tree.root.confidence = None
    tree.ladderize()
    return tree


def render(tree_path, preview=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = load_json(OUT / "inputs/taxon_labels.json")
    stats = load_json(OUT / "alignment/alignment_stats.json")
    raw = Phylo.read(tree_path, "newick")
    assert {tip.name for tip in raw.get_terminals()} == set(labels)
    # Native MEGA exports bootstrap proportions (0..1), not percentages.
    assert all(0 <= clade.confidence <= 1 for clade in raw.get_nonterminals() if clade.confidence is not None)
    tree = rooted(raw)
    if not preview:
        Phylo.write(tree, OUT / "results/ML_rooted_ids.nwk", "newick", format_branch_length="%1.12f", format_confidence="%1.4f")
        named = copy.deepcopy(tree)
        for tip in named.get_terminals():
            tip.name = labels[tip.name].get("original_label", "Nocardia_asteroides_DSM_43757_OUTGROUP")
        Phylo.write(named, OUT / "results/ML_rooted_named.nwk", "newick", format_branch_length="%1.12f", format_confidence="%1.4f")
    display = copy.deepcopy(tree)
    display.collapse_all(lambda clade: clade is not display.root and
                         ((clade.branch_length is not None and clade.branch_length <= 1e-8)
                          or (clade.confidence is not None and clade.confidence < 0.5)))
    display.ladderize()
    # Leaf order inside a polytomy is for readability only.
    for clade in display.get_nonterminals():
        if all(child.is_terminal() for child in clade.clades):
            clade.clades.sort(key=lambda child: child.name)
    if not preview:
        Phylo.write(display, OUT / "results/ML_display_collapsed.nwk", "newick", format_branch_length="%1.12f", format_confidence="%1.4f")
    tips = display.get_terminals()
    ys = {tip: len(tips) - 1 - i for i, tip in enumerate(tips)}
    def y_of(clade):
        if clade not in ys:
            child_ys = [y_of(child) for child in clade.clades]
            ys[clade] = (min(child_ys) + max(child_ys)) / 2
        return ys[clade]
    y_of(display.root)
    xs = display.depths()
    longest = max(xs.values())
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig = plt.figure(figsize=(8.27, 11.69), facecolor="white")
    ax = fig.add_axes([0.065, 0.125, 0.54, 0.75])
    ink, muted, accent = "#172b3a", "#627888", "#ad3c32"
    for clade in display.find_clades(order="preorder"):
        x, y = xs[clade], ys[clade]
        if clade.clades:
            ax.plot([x, x], [min(ys[c] for c in clade.clades), max(ys[c] for c in clade.clades)], color=ink, lw=0.8)
        for child in clade.clades:
            ax.plot([x, xs[child]], [ys[child], ys[child]], color=accent if child.name == "OUTGROUP" else ink, lw=0.8)
            if not child.is_terminal() and child.confidence is not None and child.confidence >= 0.5:
                ax.annotate(f"{child.confidence * 100:.0f}", ((x + xs[child]) / 2, ys[child]), xytext=(0, 3),
                            textcoords="offset points", ha="center", va="bottom", fontsize=6.9, color=muted,
                            bbox=dict(facecolor="white", edgecolor="none", pad=0.3))
    for tip in tips:
        name = labels[tip.name]["name"].replace("Rhodococcus ", "R. ")
        if tip.name == "OUTGROUP":
            name += "  [outgroup]"
        ax.annotate(name, (xs[tip], ys[tip]), xytext=(4, 0), textcoords="offset points", va="center", fontsize=8.1,
                    color=accent if tip.name == "OUTGROUP" else ink, annotation_clip=False)
    ax.set_xlim(-longest * 0.015, longest * 1.04)
    ax.set_ylim(-1.3, len(tips) - 0.1)
    ax.axis("off")
    scale = 0.01
    ax.plot([0, scale], [-0.9, -0.9], color=ink, lw=1.2)
    ax.plot([0, 0], [-1.03, -0.77], color=ink, lw=0.8)
    ax.plot([scale, scale], [-1.03, -0.77], color=ink, lw=0.8)
    ax.text(scale / 2, -1.12, "0,01 замены/позицию", ha="center", va="top", fontsize=7.3, color=muted)
    fig.text(0.065, 0.948, "Филогенетическое дерево 16S рРНК", fontsize=16, weight="bold", color=ink)
    fig.text(0.065, 0.918, "29 штаммов Rhodococcus и внешняя группа", fontsize=10, color=muted)
    method = "MEGA-CC 12.0.4  ·  Maximum Likelihood  ·  TN93+G (5 категорий)"
    fig.text(0.065, 0.891, method, fontsize=8.1, color=muted)
    note = ("ПРОВЕРКА ОФОРМЛЕНИЯ · НЕ ИТОГОВЫЙ РЕЗУЛЬТАТ" if preview else
            "1000 бутстреп-повторов; показаны значения ≥50%. Слабые и нулевые ветви свёрнуты.")
    fig.text(0.065, 0.092, note, fontsize=8, color=muted)
    fig.text(0.065, 0.071, f"{stats['complete_deletion_sites']} позиций без пропусков. Названия штаммов — как в задании.", fontsize=8, color=muted)
    fig.text(0.065, 0.049, "VKM Ac-2784D не включён: доступная последовательность 16S не найдена.", fontsize=8, color=muted)
    prefix = (ROOT.parent / "work/phylogeny/preview_tree") if preview else OUT / "figures/Rhodococcus_16S_ML"
    for extension in (["png"] if preview else ["png", "pdf", "svg"]):
        fig.savefig(str(prefix) + "." + extension, dpi=250, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["align", "infer", "render", "all"])
    parser.add_argument("--muscle", type=Path)
    parser.add_argument("--megacc", type=Path)
    parser.add_argument("--tree", type=Path)
    parser.add_argument("--preview", action="store_true")
    args = parser.parse_args()
    if args.stage in {"align", "all"}:
        if not args.muscle: parser.error("Укажите --muscle")
        align(args.muscle.resolve())
    if args.stage in {"infer", "all"}:
        if not args.megacc: parser.error("Укажите --megacc")
        infer(args.megacc.resolve())
    if args.stage in {"render", "all"}:
        if not args.tree: parser.error("Укажите --tree с исходным деревом MEGA")
        render(args.tree, args.preview)
