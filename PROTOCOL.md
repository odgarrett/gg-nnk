# Wet-Lab Protocol: Single-Pool Multiplexed NNK Golden Gate Library Construction

This protocol accompanies `nnk-oligo` and describes how to convert a single multiplexed IDT oPool and 2D primer matrix into a tunable, unbiased combinatorial site-saturation mutagenesis library.

---

## 1. Oligo Pool & Primer Matrix Resuspension

1. **IDT oPool (`idt_oligo_order.xlsx`):** Resuspend the single lyophilized oPool (1 pmol or 50 pmol/oligo scale) in nuclease-free TE (10 mM Tris-HCl pH 8.0, 0.1 mM EDTA) to a working concentration of **[TODO: e.g., 10–50 ng/µL or 1–10 nM per oligo]**. Aliquot and store at −20 °C.
2. **2D Amplification Primers (`primers.csv`):** Order all $F$ forward primers (`*_F{f}_F`) and $L \times M$ reverse primers (`*_L{l}M{m}_R`) at 25 nmol standard desalted scale. Resuspend to 100 µM stocks and prepare 10 µM working dilutions.

---

## 2. Sub-Pool Demultiplexing & Second-Strand Synthesis (PCR)

Each unique `(library L, fragment f, mutation tier m)` sub-pool is amplified independently from the single oPool using the corresponding `(F{f}_F, L{l}M{m}_R)` primer pair.

> **Important:** Keep PCR cycle counts as low as possible (typically **12–18 cycles**, determined by qPCR or pilot gel titration) to avoid template switching/chimera formation and amplification bias across NNK variants.

* **Polymerase:** NEB Q5 High-Fidelity 2× Master Mix (or Phusion / KAPA HiFi)
* **Reaction (25–50 µL):**
  * 2× Q5 Master Mix: 1× final
  * Forward primer (`F{f}_F`): 0.5 µM
  * Reverse primer (`L{l}M{m}_R`): 0.5 µM
  * oPool template: **[TODO: e.g., 0.1–1 ng / 1–10 fmol per oligo]**
  * Nuclease-free water to volume
* **Thermocycling:**
  1. 98 °C — 30 s
  2. **[TODO: 14–18]** cycles of:
     * 98 °C — 10 s
     * 60 °C (or optimized handle $T_a$) — 20 s
     * 72 °C — 15 s
  3. 72 °C — 2 min
* **Cleanup & Quantification:** Purify each dsDNA amplicon with a column or SPRI bead cleanup kit (e.g., NEB Monarch PCR Cleanup or 1.8× AMPure XP) and quantify accurately by **Qubit dsDNA HS** (or PicoGreen). Confirm single clean band of expected length (~100–130 bp) on a 2–3% agarose gel or TapeStation.

---

## 3. Fragment Ratio Mixing (Edit-Distance Titration)

For each sub-library $L \in \{1, \dots, S\}$ and each fragment $f \in \{1, \dots, F\}$, mix the quantified 0-mut (WT), 1-mut, and 2-mut dsDNA amplicons at your desired molar ratio $(w_0 : w_1 : w_2)$:

| Mixing Ratio (WT : 1M : 2M) | Expected AA Muts (6 frags, ~92 aa) | Typical Use Case |
|---|---|---|
| **80 : 10 : 10** | ~1.7 aa / clone | Single-mutant DMS + low-order epistasis |
| **70 : 15 : 15** | ~2.6 aa / clone | Balanced single + double mutant coverage |
| **60 : 20 : 20** | ~3.4 aa / clone | High-distance combinatorial DMS / DML (as in AVR-Pik) |

*(Use `nnk-oligo simulate --ratios W0:W1:W2` beforehand to preview your exact edit-distance and premature-stop distributions.)*

---

## 4. One-Pot Golden Gate Assembly (Per Sub-Library)

Assemble each staggered sub-library **separately** so overhangs only need to be orthogonal within a sub-library.

* **Reaction (20–50 µL, NEBridge Golden Gate BsaI-HFv2 or BsmBI-v2):**
  * Acceptor vector (e.g., `pJOG417-CEN_stop`): **[TODO: e.g., 75–100 ng / 15–30 fmol]**
  * Each mixed fragment $f = 1 \dots F$: **2:1 to 3:1 molar ratio** relative to vector (equimolar across fragments!)
  * NEB T4 DNA Ligase Buffer (10×): 1×
  * NEBridge Golden Gate Enzyme Mix (BsaI-HFv2 or BsmBI-v2): 1–2 µL
* **Thermocycling (BsaI-HFv2):**
  * 30–60 cycles of: 37 °C (5 min) → 16 °C (5 min)
  * Final inactivation: 60 °C (5 min)
  *(For BsmBI-v2, use 42 °C for the digestion step.)*
* **Purification:** Purify assembled DNA via Monarch/Zymo column (elute in 6–10 µL nuclease-free water) or drop dialysis before electroporation.

---

## 5. Transformation & Equimolar Sub-Library Pooling

> **Avoiding periodic coverage dips at GG junctions:** Unequal sub-library representation during pooling causes periodic mutation-rate dips at the over-represented sub-library's Golden Gate overhangs. To prevent this, **transform and titer each sub-library separately** (or pool purified assembled plasmid DNA strictly equimolarly by Qubit quantification before yeast transformation / screening).

1. Electroporate each sub-library into high-efficiency *E. coli* (e.g., DH5α ElectroMAX / NEB 10-beta / MC1061), plating serial dilutions to verify colony counts exceed target diversity (aim for $\ge 10^5\text{–}10^7$ transformants per sub-library depending on downstream screen).
2. Harvest and miniprep/midiprep each sub-library, quantify by Qubit, and combine sub-libraries $L_1, \dots, L_S$ at **strictly equal molar amounts**.
3. **Quality Control (Recommended):** Submit ~500 ng of PCR-amplified library insert for **Amplicon-EZ** (2×250 or 2×300 bp paired-end Illumina sequencing) and run `nnk-oligo qc` (or `notebooks/03_sequencing_qc.ipynb`) to verify assembly fidelity, positional uniformity across junctions, and amino acid completeness before starting your functional screen.
