# Layout mockups of Fig. 2 to 5: empty axes with labels and the analysis that fills each panel. No data.
import datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIGS = {
 "fig2-kernel": ("Fig. 2  The kernel", [
  ("a", "S288C position in the query region (kb)", "235 haplotypes", "projected intervals per haplotype:\ndirect hop vs transitive hop,\nalignments vs syncmer graph  [Y3]"),
  ("b", "transitive depth (-m)", "bp recall vs all pairs", "lines: wfmash giant:0.99,\ntree:5:2:0.05 (all pairs = 1)  [Y3]"),
  ("c", "region size (bp)", "query wall time (s)", "HPRC r2: impg vs Shredtools\nvs vg chunk; index cost in inset  [H2]")]),
 "fig3-graph": ("Fig. 3  From one FASTA file to a pangenome graph", [
  ("a", "step", "wall time (h) / peak memory (GB)", "align, index, partition,\npartition graphs, lace  [Y1, Y5]"),
  ("b", "measure", "impg / PGGB", "wall time, memory, graph bp,\nnodes, variant concordance  [Y5]"),
  ("c", "", "", "graph of one region\n(query, graph, gfa2vcf)\nwith its variants  [Y4]")]),
 "fig4-genotype": ("Fig. 4  Genotyping", [
  ("a", "read depth (X)", "correct haplotype pairs (fraction)", "yeast, reads simulated from\nleft-out haplotypes  [Y6]"),
  ("b", "sample", "regions genotyped", "public yeast reads  [Y6]"),
  ("c", "region set (CMRG, SV)", "high-quality calls (%)", "human: impg vs COSIGT\n(93.9%, 96.7% at 30X)  [H6]")]),
 "fig5-yeast": ("Fig. 5  Region-level analyses in yeast", [
  ("a", "PC1", "PC2", "similarity: PCA of pairwise\nidentity in one region  [Y7]"),
  ("b", "position along chromosomes (Mb)", "homologs per window", "depth  [Y7]"),
  ("c", "chromosome end", "haplotypes", "PHRs at chromosome ends\n(untangle)  [Y8]"),
  ("d", "position (kb)", "haplotypes spanning both ends", "refine: region before and after  [Y9]")]),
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
