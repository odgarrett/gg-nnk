# Quantitative Protein Screening Cost Benchmarks (`C_screen`)

This document records the primary peer-reviewed literature and empirical sources used to parameterize the downstream screening budget axis ($C_{\text{screen}}$, USD per screening campaign, excluding upfront library DNA synthesis) in **Figure 5C** (Technoeconomic Cost-per-Unit-of-Information Phase Diagram).

All benchmarks represent realistic campaign-level downstream costs faced by general protein engineers across diverse assay modalities—from ultrahigh-throughput droplet microfluidics to pooled display/selection deep mutational scanning (DMS), arrayed clonal isolation and plate screening, and low-throughput mammalian cell or purified-protein biophysical assays.

---

## Summary Table

| ID | Screening Modality | Typical Campaign Scale | Reported Unit / Component Cost (Primary Source) | Typical Campaign Downstream Spend $C_{\text{screen}}$ (USD) | Plot Anchor (USD) | Primary Reference(s) |
|---|---|---|---|---|---|---|
| `fads_ngs` | **Droplet microfluidics (FADS) + pooled amplicon NGS** | $10^6\text{–}5\times 10^7$ reactions | \$2.50–\$3.81 microfluidic chips, tips, fluorogenic substrate, and amortized instrument cost for $5\times 10^7$ drops (excluding sequencing); + \$100–\$500 pooled NGS readout | \$200–\$800 | \$500 | Agresti et al., *PNAS* 2010; Wittmann et al., *ACS Synth. Biol.* 2022 |
| `y2h_ngs_avrpik` | **Pooled Y2H selection + Illumina NGS (this study)** | 26,000 HQ variants (92 aa AVR-PikA/D) | 12×200 mL selective yeast media (~\$75) + 36 yeast plasmid minipreps (~\$115) + 72 two-step Q5 Hot Start PCRs & cleanups (~\$320) + Illumina NGS (\$2,100) | \$2,610 (single screen) | \$2,610 (pinned at 92 aa) | This study (empirical campaign) |
| `cdna_display_dms` | **Cell-free cDNA display proteolysis + NGS (mega-scale DMS)** | Up to $9\times 10^5$ domains / week | ~\$2,000 assay reagents per library (*"excluding the cost of DNA synthesis and sequencing"*); + ~\$1,500–\$3,000 multi-condition Illumina NGS across protease concentrations | \$3,500–\$5,000 (reagents alone: \$2,000) | \$3,500 | Tsuboyama et al., *Nature* 2023 |
| `ysd_facs_ngs` | **Yeast surface display (YSD) + multi-bin FACS + NGS (Tite-Seq / DMS)** | $10^4\text{–}10^6$ variants (~201 aa RBD / scFv) | Antigen & fluorescent antibody staining (~\$400–\$1,000) + 4–16 hr FACS core sorting at ~\$135/hr (\$540–\$2,160) + multi-bin yeast minipreps/PCR (~\$300–\$600) + Illumina NGS across sort bins (~\$1,500–\$4,000) | \$2,500–\$8,000 (academic in-house; CROs \$10k+) | \$4,800 | Starr et al., *Cell* 2020; Adams et al., *eLife* 2016 |
| `usortm_arrayed` | **FACS clonal arraying + barcoded Nanopore parsing (uSort-M)** | 1,000 sequence-verified isolated clones (4,743–8,569 wells) | FACS core \$135/hr (\$11.25 per 384-well plate), colony-PCR barcoding \$97.73 per 384-well plate, Nanopore \$500/Gb (+\$50/Gb); 1,000-member library at 95% coverage = \$6,000 (2× resampling) to \$6,600 (single-pass), *prior to* biochemical assays | \$6,000–\$6,600 (isolation + NGS only) | \$6,600 | Olivas et al., *ACS Synth. Biol.* 2026 |
| `robotic_plate_evseq` | **Robotic 96/384-well enzyme screen + evSeq / LevSeq** | $10^4$ reactions (~25–100 plates) + barcoded amplicon NGS | Robotic 100 µL plate assay = \$15.81M per $5\times 10^7$ reactions = \$0.316/reaction (tips \$0.20, substrate \$0.095, plates \$0.010, amortized robotics \$0.0056 → \$3,160 per $10^4$ wells) + evSeq/LevSeq barcoding & NGS (~\$1,000 one-time 96×96 primer setup + ~\$100–\$500 per 1,000 wells) | \$4,000–\$10,000 | \$6,600–\$10,000 band | Agresti et al., *PNAS* 2010; Wittmann et al., *ACS Synth. Biol.* 2022; Long et al., *ACS Synth. Biol.* 2025 |
| `mammalian_elisa_plate` | **Arrayed mammalian multiwell / commercial 96-well ELISA screen** | $10^3\text{–}10^4$ arrayed variants | Commercial 96-well ELISA kits \$420–\$1,100/plate (\$4.40–\$11.40/sample → \$4,400–\$11,400 per 1,000 variants); mammalian multiwell plate screens: DNA minipreps alone \$1–\$10/variant (>$100,000 for $10^5$ variants) | \$10,000–\$50,000 | \$25,000 | Lee et al., *Biochemistry* 2023; Jiang et al., *Anal. Chim. Acta* 2022 |
| `purified_mammalian_biophys` | **Individually purified mammalian protein / biophysical binding (HEK293 + SPR/ELISA)** | $10^2\text{–}2.5\times 10^2$ purified variants | HEK293T expression + Ni-IMAC purification consumables ~\$545/prep (\$450 transfection reagents + \$50 DNA + \$45 media); commercial CRO mammalian antibody expression + binding \$400–\$600/variant (3-CRO survey) | \$40,000–\$100,000+ | \$50,000 | Rasi et al., *Front. Immunol.* 2022; Nuclera CRO survey (2026) |

> **Modeling note on Figure 5C:** The analytical break-even curve $C_{\text{screen}}^*(L) = \frac{C_{\text{NNK}}(L) - \gamma C_{\text{epPCR}}}{\gamma - 1}$ compares equal downstream campaign spend $C_{\text{screen}}$ (holding screened variant count $N$ constant across both libraries) in the steady-state DMS regime ($N \gg L$) where each library realizes its frequency-weighted effective amino-acid diversity $D_1 = L \cdot 2^H$ ($\gamma = 16.25 / 5.21 = 3.12\times$ vs. GeneMorph II).

---

## Detailed Source Notes & Verbatim Basis

### 1. Drop-Based Microfluidics (FADS) vs. Robotic Microtiter Plate Screening
* **Citation:** Agresti, J. J., Antipov, E., Abate, A. R., Ahn, K., Rowat, A. C., Baret, J.-C., Marquez, M., Klibanov, A. M., Griffiths, A. D., & Weitz, D. A. (2010). Ultrahigh-throughput screening in drop-based microfluidics for directed evolution. *Proceedings of the National Academy of Sciences of the United States of America*, 107(9), 4004–4009.
* **DOI:** `10.1073/pnas.0910781107` | **PMCID:** `PMC2840095` | **PMID:** `20142500`
* **Verbatim cost basis (Table 1, $5 \times 10^7$ HRP enzyme reactions):**
  * **Robotic 100 µL plate screen:** 260,000 plates (\$520,000), pipette tips (\$10,000,000), amortized instruments (\$280,000), fluorogenic substrate (\$4,750,000) → **\$15.81 million total** (**\$0.316 per reaction**, or **\$3,162 per $10^4$ reactions**, excluding downstream genotyping/sequencing).
  * **Microfluidic 6 pL drops:** 2 PDMS devices (\$1.00), tips (\$0.30), amortized instruments (\$1.70), substrate (\$0.25) → **\$2.50** in Table 1 total (main text states *"under \$4"*), excluding downstream sequencing of sorted pools/hits. Adding standard pooled Illumina/Nanopore amplicon sequencing (\$100–\$500) yields a complete quantitative FADS + NGS campaign cost of **\$200–\$800**.

### 2. Pooled Y2H + NGS Deep Mutational Scanning (This Study)
* **Source:** Empirical downstream costs from our AVR-PikA/D NNK library Y2H + NGS campaign (excluding troubleshooting and upfront library synthesis).
* **Line-item breakdown (26,000 high-quality variant measurements across 12 × 200 mL selection cultures):**
  * 2.4 L yeast synthetic dropout selective media (12 × 200 mL): ~\$75
  * 36 yeast plasmid purifications (minipreps): ~\$115
  * 72 two-step Q5 Hot Start PCRs (gene amplification + indexing barcodes) and cleanups: ~\$320
  * Illumina NGS sequencing: \$2,100
  * **Total downstream spend:** **~\$2,610** (~\$0.10 per high-quality variant).

### 3. Cell-Free cDNA Display Proteolysis + NGS (Mega-Scale Folding Stability)
* **Citation:** Tsuboyama, K., Dauparas, J., Chen, J., Laine, E., Mohseni Behbahani, Y., Weinstein, J. J., Mangan, N. M., Ovchinnikov, S., & Rocklin, G. J. (2023). Mega-scale experimental analysis of protein folding stability in biology and design. *Nature*, 620(7973), 434–444.
* **DOI:** `10.1038/s41586-023-06328-6` | **PMCID:** `PMC10412457`
* **Verbatim cost basis:** *"Assaying one library (up to 900,000 sequences in our experiments) requires one week and reagents costing about US\$2,000, excluding the cost of DNA synthesis and sequencing."*
* **Campaign total:** Including Illumina deep sequencing across trypsin/chymotrypsin protease titration conditions (~\$1,500–\$3,000), a full quantitative campaign costs **~\$3,500–\$5,000**.

### 3b. Yeast Surface Display (YSD) + Multi-Bin FACS + NGS (Tite-Seq / Binding & Expression DMS)
* **Citation A:** Starr, T. N., Greaney, A. J., Hilton, S. K., Ellis, D., Crawford, K. H. D., Dingens, A. S., Navarro, M. J., Bowen, J. E., Tortorici, M. A., Walls, A. C., King, N. P., Veesler, D., & Bloom, J. D. (2020). Deep mutational scanning of SARS-CoV-2 receptor binding domain reveals constraints on folding and ACE2 binding. *Cell*, 182(5), 1295–1310.
  * **DOI:** `10.1016/j.cell.2020.08.012` | **PMCID:** `PMC7418704`
* **Citation B:** Adams, R. M., Mora, T., Walczak, A. M., & Kinney, J. B. (2016). Measuring the sequence-affinity landscape of antibodies with massively parallel titration curves. *eLife*, 5, e23156.
  * **DOI:** `10.7554/eLife.23156` | **PMCID:** `PMC5268739`
* **Cost basis:** Academic in-house quantitative YSD-DMS (e.g., 201 aa SARS-CoV-2 RBD or ~240 aa scFv) combines fluorescent antigen/epitope staining (~\$400–\$1,000), 4–16 hr of multi-bin FACS sorting across expression/titration concentrations (~\$540–\$2,160 at typical \$135/hr academic FACS core rates; cf. Olivas et al. 2026), multi-bin yeast plasmid recovery & barcoded PCR (~\$300–\$600), and Illumina NGS across 8–64 sorted bins (~\$1,500–\$4,000), totaling **~\$2,500–\$8,000** (anchor **\$4,800**; commercial CRO YSD + FACS + NGS pilot campaigns land in the low five figures USD).

### 4. Arrayed Clonal Isolation & Multiplexed Long-Read Parsing (uSort-M)
* **Citation:** Olivas, M. B., Almhjell, P. J., Petersen, L. K., Shanahan, J. D., & Fordyce, P. M. (2026). uSort-M: Scalable isolation of user-defined sequences from diverse pooled libraries. *ACS Synthetic Biology* (accepted Nov 2026; bioRxiv preprint Jan 2026).
* **DOI:** `10.1021/acssynbio.6c00404` | **Preprint DOI:** `10.64898/2026.01.12.699065` | **PMCID:** `PMC12871159` | **PMID:** `41648374`
* **Verbatim cost basis (Methods — Cost analysis & Monte Carlo resampling):**
  * FACS core facility rate: **\$135/hr** (\$70/hr instrument + \$65/hr operator) → **\$11.25 per 384-well plate** (~5 min/plate).
  * Colony-PCR barcoding (primers + PCR reagents): **\$97.73 per 384-well plate** (~\$0.25/well).
  * Commercial Nanopore sequencing (Plasmidsaurus custom pricing): **\$500 for 1 Gb**, +\$50 per additional Gb at 100× target depth.
  * **1,000-member library at 95% coverage** (realistic 2-fold skew, 30% off-target variation): **\$6,600** single-pass (8,569 sorted wells) or **\$6,000** with 2-fold iterative resampling (4,743 sorted wells)—*before* running the downstream biochemical/kinetic assay. Idealized minimum floor: \$2.58/variant.

### 5. Low-Cost Barcoded Sequencing of Arrayed 96-Well Libraries (evSeq & LevSeq)
* **Citation A:** Wittmann, B. J., Johnston, K. E., Almhjell, P. J., & Arnold, F. H. (2022). evSeq: Cost-effective amplicon sequencing of every variant in a protein library. *ACS Synthetic Biology*, 11(3), 1313–1324.
  * **DOI:** `10.1021/acssynbio.1c00592` | **PMID:** `35172576`
  * **Cost basis:** One-time outer barcode primer set (~96×96 dual-indexed primers) *"in the range of a thousand dollars"*; per-campaign commercial multiplexed NGS for nearly 1,000 arrayed variants is *"typically ~\$100 from commercial sequencing providers"* ("cents per variant" sequencing overhead on top of plate expression/assay consumables).
* **Citation B:** Long, Y., Mora, A., Li, F.-Z., Gürsoy, E., Johnston, K. E., & Arnold, F. H. (2025). LevSeq: Rapid generation of sequence-function data for directed evolution and machine learning. *ACS Synthetic Biology*, 14(1), 230–238.
  * **DOI:** `10.1021/acssynbio.4c00625`
  * **Cost basis:** Extends evSeq dual-barcoding to full-length Nanopore sequencing of arrayed 96-well directed evolution plates at low per-variant sequencing cost, emphasizing that library bias in epPCR/random libraries wastes downstream screening resources.

### 6. Arrayed Multiwell Mammalian Cell Screening & Commercial 96-Well ELISA
* **Citation A:** Lee, J., Campillo, B., Hamidian, S., Liu, Z., Shorey, M., & St-Pierre, F. (2023). Automating the high-throughput screening of protein-based optical indicators and actuators. *Biochemistry*, 62(2), 169–177.
  * **DOI:** `10.1021/acs.biochem.2c00357` | **PMCID:** `PMC9852035` | **PMID:** `36315460`
  * **Verbatim cost basis:** *"For example, the $10^5$ variants we routinely screen in a single round of SPOTlight would cost over \$100,000 with standard multiwell plate screens (given that DNA minipreps alone typically cost \$1–10 per variant)"* and Table 1 rates multiwell screening in mammalian cells as *"High"* operation cost per variant with throughput $10^2\text{–}10^3$ variants/day. For a $10^3\text{–}10^4$-variant arrayed mammalian plate campaign, consumables and sequencing span **\$10,000–\$50,000+**.
* **Citation B:** Jiang, M., Dong, T., Han, C., Liu, L., Zhang, T., Kang, Q., Wang, P., & Zhou, F. (2022). Regenerable and high-throughput surface plasmon resonance assay for rapid screening of anti-SARS-CoV-2 antibody in serum samples. *Analytica Chimica Acta*, 1208, 339830.
  * **DOI:** `10.1016/j.aca.2022.339830` | **PMCID:** `PMC9006689` | **PMID:** `35525598`
  * **Verbatim cost basis:** Commercial 96-well ELISA kits cost **\$420 to \$1,100 per plate**, corresponding to **\$4.40–\$11.40 per sample** (i.e., **\$4,400–\$11,400 per 1,000 variants** for ELISA assay kits alone, excluding expression, purification, and sequencing; regenerable SPR chips reduce sensor-only readout cost to <\$0.60/sample once proteins are expressed/prepared).

### 7. Individually Expressed & Purified Mammalian Proteins / CRO Antibody Panels
* **Citation A:** Rasi, V., Abdul Hameed, O., Matthey, P., Bera, S., Grandgenett, D. P., Salentinig, S., Walch, M., & Hoft, D. F. (2022). Improved purification of human granzyme A/B and granulysin using a mammalian expression system. *Frontiers in Immunology*, 13, 830290.
  * **PMCID:** `PMC8921980` | **PMID:** `35300343`
  * **Cost basis (Table 2, USD as of 2022):** Consumables per HEK293T recombinant protein expression & IMAC purification prep = **\$545/prep** (\$450 transfection reagents + \$50 plasmid DNA + \$45 culture media, excluding FPLC amortization and labor).
* **Industry Context (CRO Mammalian Antibody Triage):** Survey of 3 commercial CROs (Nuclera, 2026) reports **\$400–\$600 per antibody variant** for mammalian expression and binding characterization (4–8+ weeks turnaround). Even a modest panel of 100–250 purified mammalian variants represents a **\$40,000–\$100,000+** downstream characterization budget.
