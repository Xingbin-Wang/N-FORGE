# Feature definitions — 35 canonical descriptors

Frozen order. Three descriptors are nominal categorical (`pos*_category`); the other 32 are
numeric and enter the association framework.

| # | feature | family | definition |
|---|---|---|---|
| 1 | `MFE_15nt` | RNA_LOCAL | minimum free energy of the first 15 nt of the coding DNA (RNAfold 2.7.2, `--noPS`) |
| 2 | `MFE_30nt` | RNA_LOCAL | minimum free energy of the full 30-nt coding DNA |
| 3 | `GC_15` | RNA_LOCAL | GC fraction within the first 15 nt |
| 4 | `GC_30` | DNA_CODON | GC fraction over 30 nt |
| 5 | `M_cleavage` | MOTIF_LOCAL | 1 if P2 ∈ {G, A, S, T, P, C} |
| 6 | `pos1_category` | POS_P2 | amino-acid category of P2, 1–5 (**nominal**) |
| 7 | `pos1_charge` | POS_P2 | formal charge code of P2 (K/R = +1, D/E = −1, H = 0) |
| 8 | `pos1_hydro` | POS_P2 | Kyte–Doolittle hydropathy of P2 |
| 9 | `pos1_polarity` | POS_P2 | 1 if P2 is in the 11-residue polar set |
| 10–13 | `pos2_*` | POS_P3 | same, P3 |
| 14–17 | `pos3_*` | POS_P4 | same, P4 |
| 18 | `seg5_7_total_charge` | SEG_PHYS | summed formal charge over P5–P7 |
| 19 | `seg5_7_mean_hydro` | SEG_PHYS | mean hydropathy over P5–P7 |
| 20 | `seg5_7_polarity_ratio` | SEG_PHYS | polar fraction over P5–P7 |
| 21–23 | `seg8_10_*` | SEG_PHYS | same, P8–P10 |
| 24 | `global_total_charge` | SEG_PHYS | summed charge over M1–P10 |
| 25 | `global_mean_hydro` | SEG_PHYS | mean hydropathy over M1–P10 |
| 26 | `global_polarity_ratio` | SEG_PHYS | polar fraction over M1–P10; denominator = all 10 residues, so the invariant M1 contributes 0 |
| 27 | `KR_rich` | MOTIF_LOCAL | 1 if ≥3 K/R residues |
| 28 | `DE_rich` | MOTIF_LOCAL | 1 if ≥3 D/E residues |
| 29 | `KxxD` | MOTIF_LOCAL | 1 if the regular expression `K..D` matches |
| 30 | `P_rich` | MOTIF_LOCAL | 1 if ≥2 prolines |
| 31 | `Hydro_stretch` | MOTIF_LOCAL | 1 if any 4 consecutive residues lie in {A, F, I, L, M, V, W} |
| 32 | `mean_codon_freq` | DNA_CODON | mean host codon frequency over the 10 sense codons |
| 33 | `min_codon_freq` | DNA_CODON | minimum of the 10 codon frequencies |
| 34 | `low_freq_ratio_q25` | DNA_CODON | fraction of codons below the lower-quartile threshold (7.6) |
| 35 | `std_codon_freq` | DNA_CODON | standard deviation (ddof = 0) of the 10 codon frequencies |

## Scales

**Kyte–Doolittle**: A 1.8, R −4.5, N −3.5, D −3.5, C 2.5, Q −3.5, E −3.5, G −0.4, H −3.2,
I 4.5, L 3.8, K −3.9, M 1.9, F 2.8, P −1.6, S −0.8, T −0.7, W −0.9, Y −1.3, V 4.2

**Notion 1 — 11-residue polar set**: D, E, K, R, H, S, T, N, Q, Y, C. Drives `*_polarity_ratio`
and `pos*_polarity`.

**Notion 2 — eight-class partition** (drives the local descriptors and the class motifs):
uncharged polar {S,T,N,Q} · positive basic {K,R,H} · negative acidic {D,E} ·
hydrophobic aliphatic {A,V,I,L,M} · aromatic {F,W,Y} · glycine G · proline P · cysteine C.
"Polar/charged" = the union of the first three; "hydrophobic" = aliphatic ∪ aromatic.

**The two notions differ for the same peptide** (for example C is polar under notion 1 but its
own class under notion 2, and A is hydrophobic under notion 2 but not polar under notion 1).
They must never be substituted for one another.

**`pos*_category` code (1–5)**: 1 K/R · 2 D/E · 3 A/V/L/I/M/F/W · 4 S/T/N/Q/Y/C · 5 P/G/H.
This five-level code belongs to the categorical descriptors only.

## Non-estimable

`KxxD` has a single informative selection block and is reported as `NOT_ESTIMABLE`. It is never
assigned zero, and the 32-descriptor test family is never written as if it were the
31-descriptor correction set.
