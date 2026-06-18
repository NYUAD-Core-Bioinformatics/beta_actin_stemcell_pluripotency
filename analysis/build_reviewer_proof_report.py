#!/usr/bin/env python3
"""Build a figure-supported mechanistic PDF report."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (
    Image,
    ListFlowable,
    ListItem,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)


OUTDIR = Path("results")
PDF_OUT = OUTDIR / "reviewer_proof_figure_supported_report.pdf"
MD_OUT = OUTDIR / "reviewer_proof_figure_supported_report.md"


@dataclass(frozen=True)
class Figure:
    number: int
    title: str
    path: Path
    caption: str


FIGURES = [
    Figure(
        1,
        "Target-gene promoter motif landscape",
        Path("results/promoter_enrichment/target_promoter_tfbs_occurrence_threshold090.png"),
        "Descriptive promoter-proximal motif occurrence across the 18 target promoters using the conservative TSS -1 kb/+100 bp window. This panel establishes the target-gene motif-family landscape; formal motif enrichment is evaluated in the genome-wide ATAC peak analyses.",
    ),
    Figure(
        2,
        "RNA reconstruction and target-gene expression context",
        Path("results/rna_de_comparison_figures/target_gene_lfc_heatmap.png"),
        "Target-gene log2 fold-change heatmap comparing the original reviewed RNA table with reconstructed D0 DESeq2 contrasts. The figure supports the use of the reconstructed D0 DESeq2 model as the quantitative RNA layer for this analysis.",
    ),
    Figure(
        3,
        "ATAC QC and replicate structure",
        Path("results/atac_reanalysis/edgeR_no_WT3_KO2/atac_mds.png"),
        "MDS plot for the QC-clean ATAC model excluding WT3 and KO2. This supports the sensitivity model used for differential accessibility, motif enrichment, and footprinting.",
    ),
    Figure(
        4,
        "18-gene RNA and promoter-ATAC integration",
        Path("results/figures_summary/figure_2_target_genes_rna_promoter_atac.png"),
        "RNA and promoter-proximal ATAC changes across the 18-gene target set. The figure shows that the target list is biologically coherent, with strongest promoter-proximal support concentrated in a subset of genes.",
    ),
    Figure(
        5,
        "Global ATAC and TFBS overview",
        Path("results/figures_summary/figure_1_global_atac_tfbs_overview.png"),
        "Global summary of reconstructed ATAC differential accessibility and TFBS enrichment. Gained peaks are AP-1/SRF-like, whereas lost peaks are enriched for KLF/SP, STAT, TEAD/YAP, PAX, CDX, MEF2 and related families.",
    ),
    Figure(
        6,
        "Quadrant-plot context for target genes",
        Path("results/figures_summary/figure_3_target_genes_quadrant_context.png"),
        "Quadrant context for the reported target genes. This links the target list to the accessibility/transcription framework while preserving the distinction between target-set visualization and formal genome-wide inference.",
    ),
    Figure(
        7,
        "HOCOMOCO global motif enrichment",
        Path("results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2/figure_1_global_matched_family_enrichment.png"),
        "HOCOMOCO v14 CORE cross-database motif enrichment after matched-background analysis. This independently supports the global AP-1/SRF-gained and KLF/STAT/TEAD-lost motif structure.",
    ),
    Figure(
        8,
        "Target-linked motif enrichment context",
        Path("results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2/figure_2_target_linked_family_enrichment.png"),
        "Target-linked HOCOMOCO enrichment. The 18-gene set is supported as a target-gene layer within the global mechanism; the sparse target-linked peak counts mean that the global ATAC-aware motif analysis carries the formal enrichment claim.",
    ),
    Figure(
        9,
        "TF-candidate RNA support",
        Path("results/deeper_motif_enrichment_hocomoco/edgeR_no_WT3_KO2/figure_3_tf_candidate_rna_support.png"),
        "RNA support for candidate TF families implicated by motif enrichment. This panel helps distinguish family-level regulatory hypotheses from single-TF claims.",
    ),
    Figure(
        10,
        "Filtered TOBIAS footprinting by TF family",
        Path("results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/summary/candidate_hocomoco_bindetect_family_summary.png"),
        "Family-collapsed TOBIAS/BINDetect changes using the filtered HOCOMOCO candidate motif set. Positive values indicate stronger signal in the first condition of the contrast. AP-1 shifts toward KO/NLS, whereas KLF/SP, TEAD/YAP, STAT, MEF2 and CDX are WT-high.",
    ),
    Figure(
        11,
        "Filtered TOBIAS motif-level shifts",
        Path("results/footprinting/edgeR_no_WT3_KO2/tobias_filtered/summary/candidate_hocomoco_bindetect_motif_volcano.png"),
        "Motif-level TOBIAS/BINDetect shifts for the filtered HOCOMOCO set. This figure shows that the family-level footprinting pattern is supported by many individual motif models, not a single isolated motif.",
    ),
    Figure(
        12,
        "TSS-centered 20 kb target-neighborhood sensitivity",
        Path("results/target_regulatory_neighborhood_20kb/target_tss20kb_sensitivity.png"),
        "Sensitivity analysis expanding target-gene assignment from the promoter-proximal TSS -1 kb/+100 bp window to TSS-centered +/-20 kb regulatory neighborhoods. The broader window links 100 peak-gene pairs and 98 unique ATAC peaks to the 18 genes, adding distal and gene-body context while preserving the same TF-family structure.",
    ),
    Figure(
        13,
        "Regulatory evidence synthesis",
        Path("results/regulatory_synthesis_network/regulatory_synthesis_network.png"),
        "Evidence synthesis panel integrating pooled TOBIAS family shifts, global DA peak motif enrichment, and promoter-proximal plus TSS +/-20 kb target-gene motif coverage. This replaces the earlier network-style visualization because the available data support family-level convergence, not TF-to-gene or TF-to-program GRN inference.",
    ),
]


RNA_ATAC_SUMMARY = [
    ["Layer", "Quantitative support", "Figure support"],
    ["Target-promoter motif context", "Descriptive promoter-proximal motif occurrence shows broad target-promoter representation of KLF/SP, STAT, HAND, RUNX, SMAD, TEAD/YAP, T-box, PAX and AP-1 families.", "Figure 1"],
    ["RNA-seq", "16,539 D0 genes tested; 6,966 DE in KO vs WT, 4,282 DE in NLS vs WT, 3,970 DE in NLS vs KO at FDR < 0.05.", "Figure 2"],
    ["ATAC-seq", "160,037 consensus peaks tested in the QC-clean model; 31,663 DA peaks in KO vs WT and 37,270 in NLS vs WT; no FDR-significant NLS vs KO peaks.", "Figures 3 and 5"],
    ["18-gene set", "14 of 16 RNA-tested genes significant in KO vs WT; 8 of 16 significant in NLS vs WT. Promoter ATAC support is present for a smaller subset.", "Figures 1, 4 and 6"],
    ["Motif enrichment", "Global gained peaks are AP-1/SRF-like; global lost peaks are KLF/SP, STAT, TEAD/YAP, PAX, CDX, MEF2, RUNX, SMAD and T-box-like.", "Figures 5 and 7-9"],
    ["Footprinting", "Filtered TOBIAS/BINDetect supports AP-1 gain and WT-high KLF/SP, TEAD/YAP, STAT, MEF2 and CDX footprinting.", "Figures 10-11"],
    ["20 kb sensitivity", "TSS-centered +/-20 kb neighborhoods link 98 unique ATAC peaks to the 18 genes and increase target-gene coverage for AP-1, TEAD/YAP, T-box, PAX, MEF2 and CDX without changing the main TF-family model.", "Figure 12"],
    ["Evidence synthesis", "A family-level evidence panel summarizes WT-associated CDX, MEF2, TEAD/YAP, STAT, T-box, KLF/SP, PAX and RUNX footprinting, KO/NLS-associated AP-1 footprinting, global DA motif enrichment, and target-layer motif coverage.", "Figure 13"],
]


FOOTPRINT_SUMMARY = [
    ["Family", "WT / KO", "WT / NLS", "KO / NLS", "Interpretation"],
    ["AP-1", "-0.062", "-0.174", "-0.136", "Stronger in KO/NLS than WT."],
    ["KLF/SP", "0.136", "0.037", "-0.108", "WT-high; NLS partially intermediate."],
    ["TEAD/YAP", "0.171", "0.101", "-0.129", "WT-high, KO-low, NLS-intermediate."],
    ["STAT", "0.122", "0.114", "-0.020", "WT-high relative to KO and NLS."],
    ["MEF2", "0.131", "0.146", "0.008", "WT-high relative to KO and NLS."],
    ["CDX", "0.146", "0.142", "0.008", "WT-high relative to KO and NLS."],
    ["T-box", "0.057", "0.141", "0.100", "Lowest in NLS in pooled footprinting."],
    ["PAX", "0.031", "0.113", "0.001", "Heterogeneous; family median is modest."],
]


TARGET_SUPPORT = [
    ["Contrast", "RNA-significant target genes", "Promoter-ATAC significant target genes", "Both RNA and promoter ATAC"],
    ["KO vs WT", "14 of 16 tested", "5 of 17 with promoter peaks", "Col1a2, Klf5, Vcl, Lmna"],
    ["NLS vs WT", "8 of 16 tested", "7 of 17 with promoter peaks", "Col1a2, Itga1"],
]


TSS20KB_COMPARISON = [
    ["Family", "Promoter hit genes", "+/-20 kb hit genes", "Change"],
    ["KLF/SP", "18 of 18", "18 of 18", "No change"],
    ["STAT", "18 of 18", "18 of 18", "No change"],
    ["HAND", "18 of 18", "18 of 18", "No change"],
    ["TEAD/YAP", "15 of 18", "18 of 18", "+3 genes"],
    ["T-box", "15 of 18", "18 of 18", "+3 genes"],
    ["PAX", "14 of 18", "18 of 18", "+4 genes"],
    ["MEF2", "12 of 18", "18 of 18", "+6 genes"],
    ["CDX", "8 of 18", "13 of 18", "+5 genes"],
    ["AP-1", "13 of 18", "16 of 18", "+3 genes"],
]


EVIDENCE_SYNTHESIS_SUMMARY = [
    ["Evidence layer", "Definition", "Primary supported pattern"],
    ["Footprinting direction", "Mean of family median TOBIAS changes across WT vs KO and WT vs NLS.", "CDX, MEF2, TEAD/YAP, STAT, T-box, KLF/SP, PAX and RUNX are WT-high; AP-1 is the clearest KO/NLS-high family."],
    ["Global DA motif enrichment", "Best JASPAR family-level motif enrichment in KO/NLS gain and loss peak sets; cells show log2 odds ratios for FDR-significant positive enrichment.", "WT-loss peak sets are broadly enriched for KLF/SP, STAT, TEAD/YAP, CDX, MEF2, PAX, RUNX and related families; AP-1/SRF are enriched in gain sets."],
    ["18-gene target-layer coverage", "Promoter-proximal and TSS +/-20 kb motif occurrence across the 18 target genes.", "The broader 20 kb window strengthens coverage for TEAD/YAP, T-box, PAX, MEF2, CDX and AP-1 while preserving the same family-level vocabulary."],
]


SCOPE_LIMITATIONS = [
    "The original ATAC peak/count matrix was unavailable; ATAC was reconstructed from original-analysis merged BAMs with preserved read groups.",
    "The original reviewed RNA spreadsheet differs from the public-count reconstruction; reconstructed DESeq2 is used as the independent D0 RNA layer.",
    "Motif enrichment nominates sequence families; it does not prove TF occupancy.",
    "TOBIAS was run on pooled condition-level ATAC data; it supports global aggregate footprinting, not replicate-level differential binding.",
    "The TSS +/-20 kb analysis is a target-neighborhood sensitivity analysis, not a validated enhancer-gene assignment.",
    "The regulatory evidence synthesis panel summarizes quantitative evidence layers; it should not be interpreted as a GRN, direct binding map, or causal interaction map.",
    "The 18-gene target-linked motif layer is underpowered and should be framed as context.",
]


SECTIONS = [
    (
        "Supported interpretation",
        [
            "The data support a genome-wide regulatory shift after beta-actin perturbation, and the 18 genes form a biologically motivated target set embedded within that shift.",
            "Across ATAC differential accessibility, motif enrichment, and pooled footprinting, KO and NLS move away from a WT-associated KLF/SP, TEAD/YAP, STAT, MEF2 and CDX regulatory state and toward an AP-1/SRF-associated state.",
        ],
    ),
    (
        "Methods",
        [
            "D0 RNA-seq raw counts from GSE327304 were reconstructed for WT, KO and NLS samples. The primary DESeq2 model used a replicate-blocked design, replicate plus condition, because the D0 labels contained matched R1/R2/R3/R4 replicate or processing labels across conditions. Genes were retained with at least 10 counts in at least four D0 samples. Differential expression was tested with DESeq2 Wald tests and Benjamini-Hochberg adjusted p-values.",
            "ATAC-seq was reconstructed from original-analysis merged BAMs corresponding to GSE327117. Read-group tags were preserved, allowing replicate-level BAM recovery. BAM headers indicated Ensembl GRCm38 release 82, and all analyses therefore used Ensembl-style contigs. Reads were filtered for properly paired, primary, pass-QC alignments with MAPQ at least 30. Per-replicate peaks were called with MACS3 BAMPE mode and merged into 162,388 consensus peaks.",
            "Differential accessibility was modeled with edgeR quasi-likelihood tests. The main ATAC model excluded WT3 and KO2 because they were MDS and peak-depth outliers; this QC-clean model was used for downstream motif and footprinting analyses.",
            "Promoter-proximal integration used a conservative window spanning 1 kb upstream and 100 bp downstream of the annotated TSS. Consensus ATAC peaks overlapping these windows were assigned to the corresponding target genes, and each gene was summarized using the promoter-overlapping peak with the strongest differential accessibility evidence in each contrast. This layer was intended to capture proximal promoter-associated accessibility. Regulatory elements outside these promoter windows, including distal and intragenic ATAC peaks, were evaluated in the genome-wide differential accessibility, motif-enrichment, and footprinting analyses, but were not assigned to individual target genes without an explicit enhancer-gene linking model.",
            "A TSS-centered +/-20 kb sensitivity analysis was performed to assess whether the narrow promoter definition materially changed target-gene interpretation. Consensus peaks overlapping each target-gene TSS +/-20 kb interval were assigned to that gene and annotated as promoter-overlapping, gene-body, or distal-within-window. Differentially accessible linked peaks were counted at edgeR FDR < 0.05. Linked peak sequences were scanned with the same JASPAR 2024 vertebrate PWM family set and relative score threshold of 0.90 used for the promoter occurrence analysis. This analysis expands target-gene regulatory context but does not constitute a validated enhancer-gene linking model.",
            "Motif analysis was performed in three layers: descriptive promoter-proximal motif occurrence across the 18 target promoters; ATAC-aware enrichment with the tested peak universe as background; and HOCOMOCO v14 CORE cross-database analysis with motif-cluster collapse. TOBIAS/BINDetect was then run globally on pooled condition-level ATAC data using 141 filtered HOCOMOCO candidate motifs.",
            "A regulatory evidence synthesis panel was generated from three quantitative evidence layers: mean family-level TOBIAS/BINDetect changes across WT vs KO and WT vs NLS, global DA peak motif enrichment, and promoter-proximal plus TSS +/-20 kb target-gene motif coverage. This panel is a structured summary of the analyses above, not an additional hypothesis test and not an inferred GRN.",
        ],
    ),
    (
        "Results: target-promoter motif landscape",
        [
            "The 18 target promoters show broad promoter-proximal representation of the a priori motif families implicated by the global analysis. At the relative PWM threshold of 0.90, KLF/SP, STAT and HAND family motifs occur in all 18 target promoters; RUNX and SMAD occur in 17 of 18; T-box and TEAD/YAP occur in 15 of 18; PAX occurs in 14 of 18; and AP-1 occurs in 13 of 18.",
            "This descriptive promoter-proximal motif layer supports the biological coherence of the 18-gene set and provides a target-gene context for the genome-wide regulatory model. Formal motif enrichment and footprinting support are evaluated in the genome-wide ATAC peak analyses shown in subsequent figures.",
        ],
    ),
    (
        "Results: RNA and ATAC establish the phenotype",
        [
            "The reconstructed D0 DESeq2 model tested 16,539 genes. At FDR < 0.05, 6,966 genes were differentially expressed in KO vs WT, 4,282 in NLS vs WT, and 3,970 in NLS vs KO. The original reviewed RNA spreadsheet differs from the public-count reconstruction, and only three of the 18 target genes were present in that reviewed CSV. Figure 2 supports using the reconstructed DESeq2 model as the quantitative RNA layer for this integrated analysis.",
            "The QC-clean ATAC model tested 160,037 peaks. KO vs WT produced 31,663 FDR-significant differential peaks, and NLS vs WT produced 37,270. NLS vs KO produced no FDR-significant differential accessibility peaks. Figures 3 and 5 support the claim that KO and NLS are both strongly separated from WT in accessibility space but are not detectably separated from each other at the peak-level DA threshold.",
        ],
    ),
    (
        "Results: the 18 genes support the target-gene layer",
        [
            "Within the 18-gene target set, 14 of 16 RNA-tested genes were significant in KO vs WT and 8 of 16 were significant in NLS vs WT. Promoter-ATAC support was narrower: 5 of 17 target genes with promoter-overlapping peaks were significant in KO vs WT, and 7 of 17 were significant in NLS vs WT.",
            "The strongest promoter-integrated KO vs WT candidates are Col1a2, Klf5, Vcl and Lmna. The strongest promoter-integrated NLS vs WT candidates are Col1a2 and Itga1. Figures 1, 4 and 6 therefore support the 18-gene set as a biological bridge into the global mechanism, with the clearest promoter-proximal support concentrated in this subset.",
        ],
    ),
    (
        "Results: 20 kb target-neighborhood sensitivity",
        [
            "Expanding the target-gene assignment from TSS -1 kb/+100 bp to TSS-centered +/-20 kb linked 100 peak-gene pairs and 98 unique consensus ATAC peaks to the 18 genes. Of these linked peaks, 24 were differentially accessible in KO vs WT and 32 were differentially accessible in NLS vs WT at FDR < 0.05.",
            "The broader window does not overturn the promoter-proximal interpretation. Instead, it adds regulatory-neighborhood context and increases target-gene coverage for several families: TEAD/YAP and T-box increase from 15 to 18 genes, PAX from 14 to 18, MEF2 from 12 to 18, CDX from 8 to 13, and AP-1 from 13 to 16. KLF/SP, STAT and HAND remain present across all 18 genes in both windows.",
            "This result supports using the promoter panel as the focused target-gene entry point and the +/-20 kb analysis as a sensitivity layer. The 20 kb window answers a broader regulatory-neighborhood question; it does not replace chromatin-contact, enhancer-activity, or perturbation-based enhancer-gene assignment.",
        ],
    ),
    (
        "Results: global motif enrichment nominates the mechanism",
        [
            "ATAC-aware motif enrichment separates the differential peaks into two compartments. Peaks gaining accessibility in KO or NLS relative to WT are AP-1/SRF-like. Peaks losing accessibility are enriched for KLF/SP, STAT, TEAD/YAP, PAX, CDX, MEF2, RUNX, SMAD, HAND and T-box motif families.",
            "The same pattern is supported by the HOCOMOCO cross-database run. HOCOMOCO cluster collapse is important: it shows that the signal is robust at the motif-family level while discouraging overinterpretation of individual TF names. Figure 7 supports the global motif mechanism. Figure 8 supports positioning the 18-gene set as a target-linked layer within the broader genome-wide result, while Figure 9 links candidate motif families back to RNA support.",
        ],
    ),
    (
        "Results: footprinting independently supports the motif model",
        [
            "Filtered TOBIAS/BINDetect was run over 162,388 consensus peaks using 141 candidate HOCOMOCO motifs. The sign convention is first condition versus second condition: positive WT / KO means stronger estimated binding in WT than KO.",
            "The table reports family-level summaries of the TOBIAS BINDetect `change` statistic. For each motif, BINDetect compares normalized footprint-score log2 ratios at motif instances with the background log2-ratio distribution across peaks and reports a standardized differential binding effect size. Here, values are the median motif-level `change` within each TF family. They are unitless effect sizes, not log2 fold-changes or counts of bound sites. Positive values indicate higher relative footprinting signal in the first condition of the contrast, whereas negative values indicate higher relative signal in the second condition.",
            "The footprinting result matches the enrichment result. AP-1 is stronger in KO/NLS than WT. KLF/SP, TEAD/YAP, STAT, MEF2 and CDX are WT-high. Figures 10 and 11 support this as an aggregate footprinting pattern rather than an isolated single-motif result.",
        ],
    ),
    (
        "Results: regulatory evidence synthesis",
        [
            "The evidence synthesis panel integrates the local evidence layers without implying TF-to-gene or TF-to-program causality. Rows are TF families, and columns summarize pooled footprinting direction, global DA peak motif enrichment, and target-layer motif coverage.",
            "The footprinting layer places CDX, MEF2, TEAD/YAP, STAT, T-box, KLF/SP, PAX and RUNX on the WT-high side, while AP-1 is the clearest KO/NLS-high family. SMAD and HAND show weaker KO/NLS-high footprinting directionality despite broad target-layer motif coverage.",
            "The global motif enrichment layer shows that several families are enriched in loss peak sets, while AP-1 and SRF are prominent in gain peak sets. AP-1 also appears in loss peak sets, underscoring why motif enrichment alone should not be treated as directional occupancy. The target-layer coverage panel shows that the promoter and +/-20 kb analyses support the same broad TF-family vocabulary across the 18 genes.",
        ],
    ),
    (
        "Discussion: mechanistic model",
        [
            "Together, these results support a model in which WT cells maintain a regulatory compartment enriched for KLF/SP, TEAD/YAP, STAT, MEF2, CDX and related developmental or mechanotransduction motif families. KO and NLS lose accessibility or footprinting across much of this WT-associated compartment and gain AP-1/SRF-associated accessibility and footprinting.",
            "NLS should not be presented as a simple chromatin rescue. In the reconstructed ATAC model, NLS vs WT has many significant differential peaks, whereas NLS vs KO has none. Footprinting adds nuance: some families, especially KLF/SP and TEAD/YAP, appear intermediate in NLS, but the peak-level accessibility state remains closer to KO than WT.",
            "The promoter-proximal and +/-20 kb analyses answer complementary questions. The promoter panel provides a conservative target-gene motif context anchored to annotated TSSs. The +/-20 kb layer shows that the same regulatory vocabulary remains visible when nearby distal and intragenic accessible elements are included, but it does not establish enhancer-gene causality. The evidence synthesis panel therefore functions as a structured summary of convergent evidence rather than a map of proven direct regulatory interactions.",
            "These data support a candidate regulatory mechanism, but they do not by themselves establish direct TF occupancy or causal TF function. Motif enrichment identifies over-represented TF-recognition sequences in differential ATAC peaks; it does not directly measure binding. Pooled TOBIAS provides condition-level aggregate footprinting evidence and should be distinguished from replicate-level differential footprinting. Access to the original ATAC count matrix, replicate-aware motif activity or footprinting models, and orthogonal TF-occupancy or perturbation assays would strengthen causal inference.",
        ],
    ),
]


def styles() -> dict[str, ParagraphStyle]:
    sample = getSampleStyleSheet()
    return {
        "title": ParagraphStyle(
            "ReportTitle",
            parent=sample["Title"],
            fontName="Helvetica-Bold",
            fontSize=22,
            leading=27,
            alignment=TA_CENTER,
            spaceAfter=18,
        ),
        "subtitle": ParagraphStyle(
            "Subtitle",
            parent=sample["BodyText"],
            fontSize=11,
            leading=15,
            alignment=TA_CENTER,
            textColor=colors.HexColor("#444444"),
            spaceAfter=20,
        ),
        "h1": ParagraphStyle(
            "Heading1Custom",
            parent=sample["Heading1"],
            fontName="Helvetica-Bold",
            fontSize=15,
            leading=19,
            textColor=colors.HexColor("#1f2933"),
            spaceBefore=14,
            spaceAfter=8,
        ),
        "h2": ParagraphStyle(
            "Heading2Custom",
            parent=sample["Heading2"],
            fontName="Helvetica-Bold",
            fontSize=12,
            leading=15,
            textColor=colors.HexColor("#263238"),
            spaceBefore=10,
            spaceAfter=6,
        ),
        "body": ParagraphStyle(
            "BodyCustom",
            parent=sample["BodyText"],
            fontName="Helvetica",
            fontSize=9.5,
            leading=13.2,
            alignment=TA_JUSTIFY,
            spaceAfter=7,
        ),
        "caption": ParagraphStyle(
            "Caption",
            parent=sample["BodyText"],
            fontName="Helvetica-Oblique",
            fontSize=8.3,
            leading=11.2,
            textColor=colors.HexColor("#333333"),
            spaceBefore=4,
            spaceAfter=11,
        ),
        "small": ParagraphStyle(
            "Small",
            parent=sample["BodyText"],
            fontName="Helvetica",
            fontSize=7.6,
            leading=9.2,
            spaceAfter=3,
        ),
    }


def paragraph(text: str, style: ParagraphStyle) -> Paragraph:
    return Paragraph(text, style)


def table(data: list[list[str]], width: float, style_map: dict[str, ParagraphStyle]) -> Table:
    ncols = len(data[0])
    col_widths = [width / ncols] * ncols
    wrapped = [[Paragraph(str(cell), style_map["small"]) for cell in row] for row in data]
    t = Table(wrapped, colWidths=col_widths, hAlign="LEFT", repeatRows=1)
    t.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8eef3")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.HexColor("#111111")),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#b8c2cc")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 5),
                ("RIGHTPADDING", (0, 0), (-1, -1), 5),
                ("TOPPADDING", (0, 0), (-1, -1), 4),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ]
        )
    )
    return t


def add_figure(story: list, fig: Figure, doc_width: float, style_map: dict[str, ParagraphStyle]) -> None:
    story.append(PageBreak())
    story.append(paragraph(f"Figure {fig.number}. {fig.title}", style_map["h1"]))

    with PILImage.open(fig.path) as img:
        w, h = img.size
    max_width = doc_width
    max_height = 6.1 * inch
    scale = min(max_width / w, max_height / h)
    story.append(Image(str(fig.path), width=w * scale, height=h * scale))
    story.append(
        paragraph(
            f"<b>Figure {fig.number}.</b> {fig.caption} <font color='#666666'>Source: {fig.path}</font>",
            style_map["caption"],
        )
    )


def footer(canvas, doc) -> None:
    canvas.saveState()
    canvas.setFont("Helvetica", 7.5)
    canvas.setFillColor(colors.HexColor("#666666"))
    canvas.drawString(doc.leftMargin, 0.38 * inch, "Figure-supported mechanistic report")
    canvas.drawRightString(letter[0] - doc.rightMargin, 0.38 * inch, f"Page {doc.page}")
    canvas.restoreState()


def build_pdf() -> None:
    style_map = styles()
    doc = SimpleDocTemplate(
        str(PDF_OUT),
        pagesize=letter,
        rightMargin=0.6 * inch,
        leftMargin=0.6 * inch,
        topMargin=0.6 * inch,
        bottomMargin=0.58 * inch,
        title="Figure-supported mechanistic report",
    )

    story: list = []
    story.append(paragraph("Figure-Supported Mechanistic Report", style_map["title"]))
    story.append(
        paragraph(
            "D0 RNA-seq and ATAC-seq reconstruction, motif enrichment, and filtered TOBIAS footprinting",
            style_map["subtitle"],
        )
    )
    story.append(paragraph("Central conclusion", style_map["h1"]))
    story.append(
        paragraph(
            "KO and NLS conditions are best interpreted as beta-actin-perturbed regulatory states that diverge from WT. The global evidence supports AP-1/SRF gain and WT-associated KLF/SP, TEAD/YAP, STAT, MEF2 and CDX loss. The 18-gene list is supported as a biologically motivated target-gene layer within this mechanism.",
            style_map["body"],
        )
    )
    story.append(paragraph("Evidence summary", style_map["h1"]))
    story.append(table(RNA_ATAC_SUMMARY, doc.width, style_map))
    story.append(Spacer(1, 0.12 * inch))
    story.append(paragraph("Scope and limitations", style_map["h1"]))
    story.append(
        ListFlowable(
            [ListItem(paragraph(item, style_map["body"]), bulletColor=colors.HexColor("#34495e")) for item in SCOPE_LIMITATIONS],
            bulletType="bullet",
            leftIndent=16,
        )
    )

    for heading, paras in SECTIONS:
        story.append(paragraph(heading, style_map["h1"]))
        for para in paras:
            story.append(paragraph(para, style_map["body"]))
        if heading == "Results: RNA and ATAC establish the phenotype":
            story.append(table(RNA_ATAC_SUMMARY[:3], doc.width, style_map))
        if heading == "Results: the 18 genes support the target-gene layer":
            story.append(table(TARGET_SUPPORT, doc.width, style_map))
        if heading == "Results: 20 kb target-neighborhood sensitivity":
            story.append(table(TSS20KB_COMPARISON, doc.width, style_map))
        if heading == "Results: footprinting independently supports the motif model":
            story.append(table(FOOTPRINT_SUMMARY, doc.width, style_map))
        if heading == "Results: regulatory evidence synthesis":
            story.append(table(EVIDENCE_SYNTHESIS_SUMMARY, doc.width, style_map))

    story.append(paragraph("Figure-supported conclusion", style_map["h1"]))
    story.append(
        paragraph(
            "The supported final statement is: reconstructed D0 RNA-seq and ATAC-seq analyses support a broad regulatory divergence between WT and beta-actin-perturbed conditions. KO and NLS both differ strongly from WT at the chromatin accessibility level, while NLS is not detectably separated from KO by peak-level differential accessibility. Motif enrichment and pooled TOBIAS footprinting converge on AP-1-associated gain and WT-associated KLF/SP, TEAD/YAP, STAT, MEF2 and CDX reduction. The 18-gene set is supported as a target-gene layer within this global regulatory model, and the TSS +/-20 kb sensitivity analysis shows that the same regulatory vocabulary remains visible when nearby distal and intragenic ATAC peaks are included. The evidence synthesis panel summarizes these convergent layers without inferring TF-to-gene or TF-to-program causality.",
            style_map["body"],
        )
    )

    for fig in FIGURES:
        add_figure(story, fig, doc.width, style_map)

    doc.build(story, onFirstPage=footer, onLaterPages=footer)


def build_markdown() -> None:
    lines: list[str] = [
        "# Figure-Supported Mechanistic Report",
        "",
        "D0 RNA-seq and ATAC-seq reconstruction, motif enrichment, and filtered TOBIAS footprinting.",
        "",
        "## Central Conclusion",
        "",
        "KO and NLS conditions are best interpreted as beta-actin-perturbed regulatory states that diverge from WT. The global evidence supports AP-1/SRF gain and WT-associated KLF/SP, TEAD/YAP, STAT, MEF2 and CDX loss. The 18-gene list is supported as a biologically motivated target-gene layer within this mechanism.",
        "",
        "## Evidence Summary",
        "",
        "| Layer | Quantitative support | Figure support |",
        "|---|---|---|",
    ]
    for layer, support, figs in RNA_ATAC_SUMMARY[1:]:
        lines.append(f"| {layer} | {support} | {figs} |")
    lines.append("")
    lines.append("## Scope and Limitations")
    lines.append("")
    for item in SCOPE_LIMITATIONS:
        lines.append(f"- {item}")
    lines.append("")

    for heading, paras in SECTIONS:
        lines.append(f"## {heading}")
        lines.append("")
        for para in paras:
            lines.append(para)
            lines.append("")
        if heading == "Results: the 18 genes support the target-gene layer":
            lines.extend(
                [
                    "| Contrast | RNA-significant target genes | Promoter-ATAC significant target genes | Both RNA and promoter ATAC |",
                    "|---|---:|---:|---|",
                ]
            )
            for row in TARGET_SUPPORT[1:]:
                lines.append(f"| {row[0]} | {row[1]} | {row[2]} | {row[3]} |")
            lines.append("")
        if heading == "Results: 20 kb target-neighborhood sensitivity":
            lines.extend(
                [
                    "| Family | Promoter hit genes | +/-20 kb hit genes | Change |",
                    "|---|---:|---:|---|",
                ]
            )
            for row in TSS20KB_COMPARISON[1:]:
                lines.append(f"| {row[0]} | {row[1]} | {row[2]} | {row[3]} |")
            lines.append("")
        if heading == "Results: footprinting independently supports the motif model":
            lines.extend(
                [
                    "| Family | WT / KO | WT / NLS | KO / NLS | Interpretation |",
                    "|---|---:|---:|---:|---|",
                ]
            )
            for row in FOOTPRINT_SUMMARY[1:]:
                lines.append(f"| {row[0]} | {row[1]} | {row[2]} | {row[3]} | {row[4]} |")
            lines.append("")
        if heading == "Results: regulatory evidence synthesis":
            lines.extend(
                [
                    "| Evidence layer | Definition | Primary supported pattern |",
                    "|---|---|---|",
                ]
            )
            for row in EVIDENCE_SYNTHESIS_SUMMARY[1:]:
                lines.append(f"| {row[0]} | {row[1]} | {row[2]} |")
            lines.append("")

    lines.append("## Figures")
    lines.append("")
    for fig in FIGURES:
        lines.append(f"### Figure {fig.number}. {fig.title}")
        lines.append("")
        lines.append(f"![Figure {fig.number}. {fig.title}]({fig.path})")
        lines.append("")
        lines.append(f"Figure {fig.number}. {fig.caption}")
        lines.append("")

    MD_OUT.write_text("\n".join(lines) + "\n")


def verify_inputs(figures: Iterable[Figure]) -> None:
    missing = [str(fig.path) for fig in figures if not fig.path.exists()]
    if missing:
        raise FileNotFoundError("Missing figure inputs:\n" + "\n".join(missing))


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    verify_inputs(FIGURES)
    build_markdown()
    build_pdf()
    print(f"Wrote {MD_OUT}")
    print(f"Wrote {PDF_OUT}")


if __name__ == "__main__":
    main()
