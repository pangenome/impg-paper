# Layout mockups of Fig. 2 to 5: empty axes with labels and the analysis that fills each panel. No data.
import datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIGS = {
 "fig2-region": ("Fig. 2  One region across 235 haplotypes", [
  ("a", "haplotype", "homologs (copies, bp, identity)", "impg query from the S288C\ncoordinates of one gene  [F2]"),
  ("b", "", "", "graph of the region\nfrom the query output  [F2]"),
  ("c", "PC1", "PC2", "impg similarity: PCA of\npairwise identity  [F2]"),
  ("d", "position (kb)", "haplotypes spanning both ends", "impg refine: region\nbefore and after  [F2]")]),
 "fig3-graph": ("Fig. 3  From one FASTA file to a pangenome graph", [
  ("a", "position along chromosomes (Mb)", "partition", "impg partition: regions\nthe implicit graph links  [Y5]"),
  ("b", "variant type", "concordance with PGGB", "laced graph vs PGGB graph  [Y5]"),
  ("c", "", "", "variants of one region\n(query, graph, gfa2vcf)  [Y4]")]),
 "fig4-genotype": ("Fig. 4  Genotyping", [
  ("a", "read depth (X)", "correct haplotype pairs (fraction)", "yeast, reads simulated from\nleft-out haplotypes  [Y6]"),
  ("b", "position along chromosomes (Mb)", "haplotype called", "public yeast reads,\none sample  [Y6]"),
  ("c", "region set (CMRG, SV)", "high-quality calls (%)", "human: impg vs COSIGT\n(93.9%, 96.7% at 30X)  [H6]")]),
 "fig5-yeast": ("Fig. 5  Conservation and pseudo-homolog regions in yeast", [
  ("a", "position along chromosomes (Mb)", "haplotypes with a homolog", "impg depth  [Y7]"),
  ("b", "chromosome end", "haplotypes with a PHR", "impg untangle  [Y8]"),
  ("c", "position from the end (kb)", "haplotype", "one chromosome end: target\nchromosome per segment  [Y8]")]),
 "figS1-cost": ("Supplementary Fig. S1  Cost and speed", [
  ("a", "step", "wall time (h) / peak memory (GB)", "align, index,\npartition, partition\ngraphs, lace  [Y1, Y5]"),
  ("b", "measure", "impg / PGGB", "wall time, memory,\ngraph size  [Y5]"),
  ("c", "transitive depth (-m)", "bp recall vs all pairs", "giant:0.99, tree:5:2:0.05\n(all pairs = 1)  [Y3]"),
  ("d", "region size (bp)", "query wall time (s)", "HPRC r2: impg\nvs Shredtools\nvs vg chunk  [H2]")]),
}
for name, (title, panels) in FIGS.items():
    fig, axes = plt.subplots(1, len(panels), figsize=(7.0, 2.6))
    for ax, (lab, xl, yl, what) in zip(axes, panels):
        ax.set_xlabel(xl, fontsize=7); ax.set_ylabel(yl, fontsize=7)
        ax.set_xticks([]); ax.set_yticks([])
        ax.text(0.5, 0.5, what, ha="center", va="center", fontsize=6.5, color="0.4", style="italic", transform=ax.transAxes)
        ax.text(-0.08, 1.04, lab, fontsize=10, weight="bold", transform=ax.transAxes)
        if not xl: ax.axis("off"); ax.add_patch(plt.Rectangle((0, 0), 1, 1, fill=False, ls="--", ec="0.6", transform=ax.transAxes))
    fig.suptitle(title + "   (mockup, no data)", fontsize=8, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(f"fig/{name}.pdf"); plt.close(fig)
    print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] wrote fig/{name}.pdf with {len(panels)} panels")
