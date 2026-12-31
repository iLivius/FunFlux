# AUGUSTUS models and Tiberius on three public genomes

AUGUSTUS predicts gene structures with a species-specific model, a set of parameters that
describes features such as splice sites, exon and intron lengths, and codon usage. By default,
with column 4 of the
[annotation parameter table](../reference/configuration.md#annotation-parameter-table) left
empty, funannotate trains this model on your own genome. You can instead name a stored model in
column 4, one already trained on another species. This page reports a benchmark that tested this
choice on three public fungal genomes with curated annotations. It also measured how much
Tiberius, FunFlux's second gene finder, contributes on species it was not trained on. Read it to
decide what to put in column 4, and to see what each gene finder adds to the final gene models.

No stored model, and not the optimised training either, gave better final gene models on all
three genomes, so leaving column 4 empty remains the advice. Tiberius made the largest difference
of any setting: 7 to 10 points of gene F1, the page's measure of how well the genes agree with the
reference. Scored on their own, Tiberius's gene models were 1.5 to 2.6 points of gene F1 above
FunFlux's final gene models. FunFlux still combines them with the protein evidence and with
funannotate's own gene finders, which are trained on the genome itself and may matter more for
fungi far from the species Tiberius was trained on
([Tiberius's weight in EVidenceModeler](#tiberius-weight)).

<div class="grid cards" markdown>

-   :material-dna:{ .lg .middle } **3 public genomes**

    ---

    *Fusarium graminearum*, *Aspergillus nidulans* and *Cryphonectria parasitica*, each with a
    curated reference annotation

-   :material-swap-horizontal:{ .lg .middle } **22 stored-model tests**

    ---

    11 different AUGUSTUS models, from the genome's own species to another phylum, plus the
    slower optimised training

-   :material-repeat:{ .lg .middle } **201 runs**

    ---

    12 full runs, 28 copies in which AUGUSTUS ran again, and 161 EVidenceModeler reruns; a
    difference of 1 gene-F1 point or less counts as none

-   :material-check-decagram:{ .lg .middle } **Leave column 4 empty**

    ---

    no stored model and no optimisation beat training on the genome on all three genomes

</div>

!!! abstract "Terms used on this page"

    | | |
    |---|---|
    | **Tiberius** | a deep-learning gene finder with a `fungi` model its authors trained on 306 fungal species; on by default, it adds its gene models to funannotate's evidence. Unlike AUGUSTUS, it is not trained on your genome |
    | **stored AUGUSTUS model** | the AUGUSTUS parameters trained earlier for one species, kept in `trained_species/` of the funannotate database; named in column 4, they are used as they are |
    | **training on the genome** | the default with column 4 empty: funannotate trains AUGUSTUS on the genome's own BUSCO genes |
    | **optimisation** | `parameters.prediction.augustus_optimize: true`, for samples with column 4 empty: after the training on the genome, AUGUSTUS tunes settings that the default training keeps fixed, by training on part of the BUSCO genes and testing on the rest; it takes about a quarter of an hour more |
    | **BUSCO training genes** | the conserved genes funannotate finds with the BUSCO `dikarya` set and trains SNAP, GlimmerHMM and, by default, AUGUSTUS on |
    | **EVidenceModeler** | the program funannotate runs to combine the models of all gene finders and the protein alignments into one gene set, giving each source a weight |
    | **matching gene** | a FunFlux gene whose coding exons have the same introns as a reference gene; its start and stop may differ a little. A gene without introns matches when the two overlap almost completely |
    | **sensitivity** | the share of reference genes with a matching FunFlux gene |
    | **precision** | the share of FunFlux genes that match a reference gene |
    | **gene F1** | the balance of sensitivity and precision, 2 × sensitivity × precision / (sensitivity + precision), in points from 0 to 100 |
    | **exact-CDS F1** | the same score with a stricter match: the same start codon, stop codon and splice sites |
    | **seed** | a number that fixes the order in which EVidenceModeler breaks ties between equally good models. FunFlux does not fix it, so two runs on the same genome can differ at a few genes ([Run-to-run differences](run-to-run-differences.md)) |

!!! warning "Three genomes are a small sample"

    - **Three Ascomycota.** All three genomes belong to the Pezizomycotina, two to the
      Sordariomycetes and one to the Eurotiomycetes. Nothing here shows how the settings behave on
      Basidiomycota, yeasts or early-diverging fungi.
    - **Three finished genomes.** All three are near-complete reference assemblies, annotated in
      `contigs` mode. A fragmented draft assembly may behave differently; for example, it can yield
      too few BUSCO genes for training, a case not tested here.
    - **The references are not perfect answer keys.** A FunFlux gene that differs from the
      reference is not necessarily wrong. In *C. parasitica*, 15.8 % of the reference models are
      partial (their start or stop codon lies outside the model), and the reference proteins reach
      only 88.5 % BUSCO completeness, against 99.3 % for FunFlux's.
    - **The protein evidence** came from two species of the same genus for *F. graminearum* and
      *A. nidulans*, but from two species of another family of the same order for
      *C. parasitica*. The more distant the evidence, the more the result rests on the gene
      finders.
    - **GeneMark-ES was off**, as it is by default. With GeneMark-ES on, the results may differ.
    - **Own-species and same-genus models** are reported but did not count towards any verdict.
      The own-species models were probably trained on gene models of the same strains, so they had
      seen part of the answer, and same-genus models exist for only one of the three genomes.

## Why this was tested { #why }

FunFlux 1.1.0 required an AUGUSTUS model name in column 4. Since FunFlux 2.0.0 the column may be
left empty, and AUGUSTUS is then trained on the genome's own BUSCO genes. Training uses only the
conserved genes BUSCO finds, at most 1,312 with the `dikarya` set, while a stored model was
usually trained on a larger, curated gene set of its species. A stored model of a close relative
could therefore be the better choice. AUGUSTUS models supported by the protein evidence count
double in EVidenceModeler, so the choice could reach the final genes. The benchmark asked whether
a stored model, at increasing distance from the genome, or the slower optimised training gives
more accurate final gene models than the default, and whether the answer depends on Tiberius.

## The three genomes { #genomes }

The genomes were chosen for their curated annotations and for their distance from the species
Tiberius was trained on. FunFlux annotated each reference genome as it is, in `contigs` mode,
without assembling it.

| Genome | Assembly and annotation | Protein-coding genes | How the annotation was made | Closest relatives among the 306 species Tiberius was trained on | Stored AUGUSTUS model of its own |
|---|---|---|---|---|---|
| *Fusarium graminearum* PH-1 | GCA_900044135.1 (GenBank, Rothamsted Research, 2017) | 14,143 | re-annotated with RNA-seq evidence and four gene predictors, then curated by hand ([King et al. 2015](../about/citation.md#validation-references)) | 10 *Fusarium* species, among them *F. pseudograminearum* | `fusarium_graminearum` |
| *Aspergillus nidulans* FGSC A4 | GCF_000011425.1 (RefSeq) | 10,453 | re-annotated by fungal biologists in a community effort, submitted by Eurofung ([Wortman et al. 2009](../about/citation.md#validation-references)) | 30 *Aspergillus* species | `aspergillus_nidulans` |
| *Cryphonectria parasitica* EP155 | GCF_011745365.1 (RefSeq, from JGI) | 11,587 | gene predictors filtered by EST, completeness and homology support ([Crouch et al. 2020](../about/citation.md#validation-references)) | none of its genus or family, one of its order (*Diaporthe amygdali*); the Tiberius authors held it out as a test species | none |

Mitochondrial sequences were removed from the genomes first, because FunFlux's mitochondrion
screen is off in `contigs` mode by default and their genes would have been predicted with the
nuclear genetic code. The genes on them were left out of the scoring.

## How the runs were made { #runs }

Apart from the protein evidence, every run kept the defaults of FunFlux 2.1.0, whose gene
prediction is the same as in 2.2.0 and 2.3.0, and each changed one thing against the default run
of its genome.

| Setting | FunFlux's default | In the benchmark |
|---|---|---|
| Column 4 | empty: AUGUSTUS trained on the genome | empty, or one stored model, or empty with `augustus_optimize: true` |
| Tiberius | on | on, and every run again with Tiberius off |
| GeneMark-ES | off | off |
| BUSCO set for training | `dikarya` | `dikarya` |
| Column 3, protein evidence | proteins of related fungi | the proteomes of two related species, the same in every run of a genome: of the same genus for *F. graminearum* and *A. nidulans*, of another family of the same order for *C. parasitica* (accessions under [Data](#data)) |
| UniProt Swiss-Prot, always added | all entries | without the 1,490 entries of the three benchmark species, so that the evidence could not contain the answer |

The stored models were tested at three distances that counted for the verdict, two models per
distance, so that one poor model could not pass for an effect of distance. Where the database holds
a model of the genome's own species or genus, it was tested too. "Other class" means another class
of the same phylum, the Ascomycota:

| Distance | *F. graminearum* | *A. nidulans* | *C. parasitica* | Counts for the verdict |
|---|---|---|---|---|
| own species | `fusarium_graminearum` | `aspergillus_nidulans` | – | no |
| same genus | – | `aspergillus_fumigatus`, `aspergillus_oryzae` | – | no |
| same class | `neurospora_crassa`, `magnaporthe_grisea` | `coccidioides_immitis`, `histoplasma_capsulatum` | `neurospora_crassa`, `fusarium_graminearum` | yes |
| other class | `botrytis_cinerea`, `aspergillus_nidulans` | `neurospora_crassa`, `botrytis_cinerea` | `botrytis_cinerea`, `aspergillus_nidulans` | yes |
| Basidiomycota | `coprinus`, `ustilago_maydis` | `coprinus`, `ustilago_maydis` | `coprinus`, `ustilago_maydis` | yes |

The database also holds `fusarium`, a model of *F. graminearum* itself from 2005; it was not
tested.

Each genome had one full FunFlux run with the default settings, the default run. Every other
setting was tested in a copy of that run's folder, in which only AUGUSTUS and the steps after it
ran again. Scripts written for this benchmark did the copying and the reruns; they are not part of
FunFlux. The other gene finders' predictions therefore stayed exactly the same, which matters
because GlimmerHMM's training is random: two full runs with identical settings already differ a
little for that reason alone. Each genome also had three checks:

- **two more full default runs**, to measure how much a repeated run differs;
- **one stored model run as a full FunFlux run**, which gave the same gene F1 as its copy-based
  twin within 0.1 point on all three genomes;
- **a copy in which AUGUSTUS was trained on the genome again**, which gave exactly the gene
  models of the default run.

EVidenceModeler then combined the gene models of every setting three times, with seeds 0, 1 and
2. Each gene F1 and exact-CDS F1 of the final gene models on this page is the mean of the three;
BUSCO completeness and the sources of the final gene models come from seed 0. The Tiberius-off
results come from the same runs, with EVidenceModeler run again without Tiberius's models, which
enter funannotate only at this step. In all, the benchmark made 12 full runs, 28 copies (22 stored
models, 3 optimisations and 3 retrainings) and 161 EVidenceModeler reruns, 18 of them for the
[Tiberius weight test](#tiberius-weight).

## How the gene models were scored { #scoring }

FunFlux's protein-coding genes were compared with the reference genes by their coding exons only,
with gffcompare 0.12.10 ([Pertea & Pertea 2020](../about/citation.md#validation-references)). A
FunFlux gene matches a reference gene when gffcompare gives it the class `=`, meaning the same
introns. The scores then count genes:

- **Sensitivity** is the share of reference genes with a matching FunFlux gene, and **precision**
  the share of FunFlux genes with a matching reference gene. **Gene F1** balances the two, and was
  the score that decided.
- **Exact-CDS F1** asks for the same start and stop codons too. A verdict needed it to point the
  same way as gene F1.
- **The BUSCO training genes were left out**, on both sides: 9 to 12 % of the reference genes (a
  BUSCO gene can overlap more than one of them), and the FunFlux genes that overlap them. They
  are the genes AUGUSTUS is trained on by default, so they would have favoured training over any
  stored model.

For example, on *F. graminearum* with the default settings, 8,420 of the 12,805 reference genes
outside the BUSCO genes had a matching FunFlux gene, a sensitivity of 65.8 %, and those 8,420
were 81.6 % of FunFlux's 10,320 genes there. Gene F1 is then 72.8 points.

**A difference of 1 point or less counted as no difference.** The same setting, run again as a
full run, or with EVidenceModeler run again with another seed or without a seed, changed gene F1
by at most 0.13 points, so 1 point lies far above that noise. It was fixed before any result as
the smallest difference that would change the advice. The verdict rules were fixed at the same
time:

| Verdict for a distance | Rule |
|---|---|
| helps | every model at that distance gains more than 1 point on every genome |
| avoid | every model loses more than 1 point on *F. graminearum* and on *C. parasitica* |
| no difference | every model stays within 1 point |
| mixed: no clear effect | anything else |
| optimisation becomes the default | it gains more than 1 point on all three genomes |

The avoid rule leaves *A. nidulans* aside. On every genome, funannotate's BUSCO step finds the
training genes by running AUGUSTUS with the *A. nidulans* parameters. On *A. nidulans* these are
its own parameters, so its training genes are unusually good and stored models look worse there.

## What the default gets right { #baseline }

With the default settings, two in three *F. graminearum* reference genes have a matching FunFlux
gene, as do about half of the *A. nidulans* genes and two in five of the *C. parasitica* genes:

| | *F. graminearum* | *A. nidulans* | *C. parasitica* |
|---|---|---|---|
| Reference genes scored (outside the BUSCO genes) | 12,805 | 9,151 | 10,326 |
| FunFlux genes scored | 10,320 | 8,690 | 9,454 |
| Sensitivity | 65.8 % | 53.0 % | 43.4 % |
| Precision | 81.6 % | 55.8 % | 47.4 % |
| **Gene F1** | **72.8** | **54.3** | **45.3** |
| Exact-CDS F1 | 68.1 | 51.1 | 35.6 |
| Gene F1 on all genes, BUSCO genes included | 74.8 | 56.5 | 46.8 |
| Exon F1, all genes | 81.1 | 70.6 | 60.7 |
| Gene F1 with Tiberius off | 65.5 | 46.2 | 35.2 |
| BUSCO complete, FunFlux (reference) | 99.4 % (99.5 %) | 97.8 % (93.4 %) | 99.3 % (88.5 %) |

- **Exon F1** comes from gffcompare's exon level: most exons are right even where a gene has one
  wrong intron, and a single wrong exon is enough to make a gene count as not matching.
- **BUSCO complete** is the share of the 2,826 genes of the BUSCO `ascomycota_odb12` set found
  complete among the proteins (BUSCO 6.0.0), with the reference annotation's own proteins in
  brackets. FunFlux finds conserved genes that the *A. nidulans* and *C. parasitica* references
  lack or hold only in part.
- **Why these numbers are lower than on the validation page.** On *Botrytis cinerea* B05.10,
  about 90 % of the genes matched
  ([Validation on public genomes](../about/validation.md#gene-models)). The comparable score
  here, gffcompare's locus F1 on all genes, is about 75, 57 and 47. Several things differ, and
  the benchmark did not separate them. On B05.10, the reference annotation's own proteins were
  the evidence and Tiberius had been trained on the species, while two of the references here
  lack conserved genes. Leaving out the BUSCO genes accounts for only about 2 points.

## Stored AUGUSTUS models and optimisation { #augustus-models }

The chart compares three ways of setting up AUGUSTUS, each with Tiberius on and with Tiberius
off. Nothing else changed between the runs of a genome.

| Setup | Column 4 | `augustus_optimize` | What AUGUSTUS uses | In the chart |
|---|---|---|---|---|
| training on the genome, the default | empty | `false` | a model trained on the genome's own BUSCO genes | the zero line, named above each panel |
| a stored model | the model's name | not used | the stored model, as it is | one row per model, above the thin line |
| optimisation | empty | `true` | the same training on the genome, then a slower tuning step | the row below the thin line |

![Dot plot in three panels, one per genome. A vertical line at zero, named above each panel, is training on the genome, the default with column 4 empty; every dot is measured against it. Each row above a thin line is one stored AUGUSTUS model, labelled with its distance from the genome; the row below the thin line is optimisation, the same training with augustus_optimize set to true. Each dot gives the change in gene F1 with the same Tiberius setting: red with Tiberius on, grey with Tiberius off, joined by a line. Hollow dots mark own-species and same-genus models, which did not count for the verdict. A grey band marks plus or minus one point. With Tiberius on, the red dots lie between minus 1.3 and plus 1.9 points, most of them inside the band; with Tiberius off, the grey dots spread from minus 5.7 to plus 2.7 points.](../assets/benchmark/model_choice_light.svg#only-light)
![Dot plot in three panels, one per genome. A vertical line at zero, named above each panel, is training on the genome, the default with column 4 empty; every dot is measured against it. Each row above a thin line is one stored AUGUSTUS model, labelled with its distance from the genome; the row below the thin line is optimisation, the same training with augustus_optimize set to true. Each dot gives the change in gene F1 with the same Tiberius setting: red with Tiberius on, grey with Tiberius off, joined by a line. Hollow dots mark own-species and same-genus models, which did not count for the verdict. A grey band marks plus or minus one point. With Tiberius on, the red dots lie between minus 1.3 and plus 1.9 points, most of them inside the band; with Tiberius off, the grey dots spread from minus 5.7 to plus 2.7 points.](../assets/benchmark/model_choice_dark.svg#only-dark)

- **Each dot is measured against the zero line.** A dot to the right means a higher gene F1 than
  training on the genome gave, a dot to the left a lower one. The grey band spans 1 point either
  side of zero: a dot inside it counts as no difference, and only the red dots outside it are
  labelled with their value.
- **Red dots are with Tiberius on**, FunFlux's default, and **grey dots with Tiberius off**. Each
  colour is measured against training on the genome with the same Tiberius setting. A grey dot
  therefore shows how much the AUGUSTUS setup matters without Tiberius, not what Tiberius adds;
  [the next section](#why-little) shows that.
- **A line joins the two dots of each row.** Most red dots sit closer to zero than their grey
  partners: with Tiberius on, the AUGUSTUS setup matters less.
- **Hollow dots** are the own-species and same-genus models, which did not count for the verdict.
  The own-species models were probably trained on genes of the very strains scored here, and
  same-genus models exist for only one of the three genomes.

The tables give the same numbers, with the verdict of each distance:

=== "Tiberius on (the default)"

    | Distance | *F. graminearum* | *A. nidulans* | *C. parasitica* | Verdict |
    |---|---|---|---|---|
    | own species | `fusarium_graminearum` +1.9 | `aspergillus_nidulans` +0.1 | – | reported only |
    | same genus | – | `aspergillus_fumigatus` +0.1, `aspergillus_oryzae` −0.1 | – | reported only |
    | same class | `neurospora_crassa` −0.2, `magnaporthe_grisea` −0.5 | `coccidioides_immitis` −0.4, `histoplasma_capsulatum` −1.3 | `neurospora_crassa` +0.7, `fusarium_graminearum` +0.1 | mixed |
    | other class | `botrytis_cinerea` +1.6, `aspergillus_nidulans` +1.4 | `neurospora_crassa` −0.5, `botrytis_cinerea` −0.6 | `botrytis_cinerea` 0.0, `aspergillus_nidulans` +0.6 | mixed |
    | Basidiomycota | `coprinus` 0.0, `ustilago_maydis` −1.1 | `coprinus` −0.4, `ustilago_maydis` −1.2 | `coprinus` −0.1, `ustilago_maydis` −0.4 | mixed |
    | optimisation (`augustus_optimize: true`) | +0.1 | −0.1 | +0.1 | leave off |

=== "Tiberius off"

    | Distance | *F. graminearum* | *A. nidulans* | *C. parasitica* | Verdict |
    |---|---|---|---|---|
    | own species | `fusarium_graminearum` +2.2 | `aspergillus_nidulans` +1.5 | – | reported only |
    | same genus | – | `aspergillus_fumigatus` +1.0, `aspergillus_oryzae` +0.7 | – | reported only |
    | same class | `neurospora_crassa` −1.7, `magnaporthe_grisea` −2.5 | `coccidioides_immitis` −0.9, `histoplasma_capsulatum` −2.2 | `neurospora_crassa` +2.7, `fusarium_graminearum` +0.7 | mixed |
    | other class | `botrytis_cinerea` +1.5, `aspergillus_nidulans` +1.9 | `neurospora_crassa` −1.7, `botrytis_cinerea` −0.7 | `botrytis_cinerea` −0.3, `aspergillus_nidulans` +1.8 | mixed |
    | Basidiomycota | `coprinus` −1.3, `ustilago_maydis` −4.2 | `coprinus` −3.3, `ustilago_maydis` −5.7 | `coprinus` 0.0, `ustilago_maydis` −0.8 | mixed |
    | optimisation (`augustus_optimize: true`) | −0.2 | 0.0 | +0.2 | leave off |

With Tiberius on, the default setting, every distance is mixed: at each distance, one or two
results moved gene F1 by more than 1 point, between −1.3 and +1.6, while all the others stayed
within 1 point. The two Basidiomycota models never raised gene F1, but lowered it by more than 1 point only
twice. Optimisation changed gene F1 by 0.1 point or less. Where a model moved gene F1 by more
than 1 point, exact-CDS F1 moved the same way.

- **Own-species models.** `fusarium_graminearum` gained 1.9 points on its own species, while
  `aspergillus_nidulans` gained 0.1. Both may have been trained on gene models of the very strains
  scored here.
- **With Tiberius off**, the models matter more. They moved gene F1 by −5.7 to +2.7 points, and
  the Basidiomycota models lost 1.3 to 5.7 points on *F. graminearum* and *A. nidulans*, though
  not on *C. parasitica*. Every distance is still mixed.
- **Many genes change, but gains and losses cancel.** A final gene model counts as changed when no
  final model of the default run has exactly its coding exons. With Tiberius on, a stored model
  changed 6 to 13 % of the final gene models (optimisation 2 to 6 %), yet gene F1 moved by less
  than 2 points: about as many changed genes became matches as stopped matching. With Tiberius
  off, a stored model changed 14 to 30 % of them.
- **The partial reference models of *C. parasitica*** change no verdict. Scored on its complete
  reference models alone, every verdict stays the same, and each change in gene F1 shifts by 0.2
  point at most.
- **BUSCO completeness** stayed within 1 point of the default with Tiberius on, for every model
  on every genome.

## Why the AUGUSTUS choice matters so little { #why-little }

![Bar charts in three panels, one per genome, with gene F1 outside the BUSCO training genes for four gene sets: AUGUSTUS alone, Tiberius alone, FunFlux with Tiberius off and FunFlux with the default settings. Tiberius alone scores highest in every genome, slightly above FunFlux's default; AUGUSTUS alone scores lowest.](../assets/benchmark/gene_finders_light.svg#only-light)
![Bar charts in three panels, one per genome, with gene F1 outside the BUSCO training genes for four gene sets: AUGUSTUS alone, Tiberius alone, FunFlux with Tiberius off and FunFlux with the default settings. Tiberius alone scores highest in every genome, slightly above FunFlux's default; AUGUSTUS alone scores lowest.](../assets/benchmark/gene_finders_dark.svg#only-dark)

The predictions of AUGUSTUS and of Tiberius were also scored on their own, the same way as the
final gene models. AUGUSTUS alone, trained on the genome, scores 12 to 14 points below Tiberius
alone. Combining all gene finders without Tiberius lifts AUGUSTUS's score by 2 to 4 points, and
adding Tiberius lifts it by another 7 to 10.

| Gene F1, outside the BUSCO genes | *F. graminearum* | *A. nidulans* | *C. parasitica* |
|---|---|---|---|
| AUGUSTUS alone, trained on the genome | 61.9 | 43.5 | 32.8 |
| Tiberius alone | 75.4 | 55.9 | 46.8 |
| FunFlux, Tiberius off | 65.5 | 46.2 | 35.2 |
| FunFlux, default | 72.8 | 54.3 | 45.3 |

Tiberius alone scores above FunFlux's default on all three genomes, by 1.5 to 2.6 points.
[Tiberius's weight in EVidenceModeler](#tiberius-weight) tests whether giving Tiberius more say
closes that gap.

A stored model changes AUGUSTUS's own predictions far more than the final gene models. On
*F. graminearum*, AUGUSTUS alone scored 43.9 with `ustilago_maydis` against 61.9 when trained on
the genome, 18 points lower, while the final gene models lost 1.1 points. EVidenceModeler absorbs
most of a poor AUGUSTUS model, because most final gene models are Tiberius models:

![Stacked bars, one per genome, splitting the final gene models of the default run by the gene finders whose model each one is identical to. Tiberius's model but not AUGUSTUS's: 24, 37 and 41 percent; the same model from Tiberius and AUGUSTUS: 67, 53 and 49 percent; AUGUSTUS's model but not Tiberius's, only SNAP's or GlimmerHMM's model, and new combinations made by EVidenceModeler share the remaining 9 to 11 percent.](../assets/benchmark/model_sources_light.svg#only-light)
![Stacked bars, one per genome, splitting the final gene models of the default run by the gene finders whose model each one is identical to. Tiberius's model but not AUGUSTUS's: 24, 37 and 41 percent; the same model from Tiberius and AUGUSTUS: 67, 53 and 49 percent; AUGUSTUS's model but not Tiberius's, only SNAP's or GlimmerHMM's model, and new combinations made by EVidenceModeler share the remaining 9 to 11 percent.](../assets/benchmark/model_sources_dark.svg#only-dark)

A final gene model counts as coming from a gene finder when its coding exons are exactly those of
one of that gene finder's models. Several gene finders can have predicted the same model, so each
final model goes into one group: Tiberius and AUGUSTUS, Tiberius but not AUGUSTUS, AUGUSTUS but
not Tiberius, only SNAP or GlimmerHMM, or none of them, a new combination made by
EVidenceModeler.

In the default runs, about 90 % of the final gene models (89.5 to 91.2 %) are identical to a
Tiberius model, and for half to two thirds of all genes AUGUSTUS predicted exactly the same
model. Models that only AUGUSTUS predicted make up 3 to 5 % of the final genes, models of only
SNAP or GlimmerHMM 2 to 4 %, and new combinations 2 to 3 %.

## Tiberius on species it has not seen { #tiberius-unseen }

The Tiberius authors list the species they trained the `fungi` model on, the species they used
to check it while training (validation species), and the species they held out to measure it
afterwards (test species). None of the three benchmark species is a training or validation
species. *F. graminearum* and *A. nidulans* have many relatives of the same genus among the
training species, while *C. parasitica* has none of its genus or family and is one of the test
species. Tiberius's lead was not smaller on *C. parasitica*. The differences come from the
unrounded scores, so they can differ by 0.1 from the rounded scores in the tables above:

| | *F. graminearum* | *A. nidulans* | *C. parasitica* |
|---|---|---|---|
| Closest relatives in Tiberius's training | 10 *Fusarium* species | 30 *Aspergillus* species | one species of the same order |
| Tiberius alone, minus AUGUSTUS alone | +13.5 | +12.3 | +14.0 |
| FunFlux with Tiberius, minus FunFlux without | +7.3 | +8.1 | +10.1 |

- **The partial reference models** do not explain the lead. On the complete reference models of
  *C. parasitica* alone, Tiberius alone scores 50.2, FunFlux's default 48.7 and AUGUSTUS alone
  35.7.
- **The protein evidence** may explain part of it. *C. parasitica* also had the most distant
  evidence, two species of another family, which leaves more to the gene finders. The two
  causes cannot be separated here.
- **Further from the training species**, three genomes cannot tell. In the file that describes
  the model, `model_cfg/fungi.yaml`
  ([Tiberius `fungi` model](../about/citation.md#validation-references)), its authors report an
  intron-chain F1 (genes with every intron right) of 48.7 on 35 Basidiomycota and 62.0 on 44
  Sordariomycetes kept out of training. Their scoring differs from this page's, so the numbers
  cannot be compared directly.

## Tiberius's weight in EVidenceModeler { #tiberius-weight }

Tiberius alone scored above FunFlux's final gene models on all three genomes, by 1.5 to 2.6
points. EVidenceModeler gives Tiberius's models weight 1, the same as SNAP's and GlimmerHMM's,
while AUGUSTUS models with more than 90 % of their exons supported by the proteins count 2. A
higher weight could bring the final gene models closer to Tiberius's own, so EVidenceModeler was
run again on the default runs with Tiberius at weight 2 and at weight 3, three times each. The
rule was fixed before any result: a weight would replace 1 only if it gained more than 1 point of
gene F1 on all three genomes, with exact-CDS F1 gaining too.

![Line charts in three panels, one per genome, with the change in gene F1 when Tiberius's weight in EVidenceModeler rises from 1, the default, to 2 and 3. A grey band marks plus or minus one point, and a dashed line marks Tiberius alone. On Fusarium graminearum gene F1 rises by 1.80 at weight 2 and 2.46 at weight 3; on Aspergillus nidulans by 0.81 and 0.97, inside the band; on Cryphonectria parasitica by 1.35 and 1.34.](../assets/benchmark/tiberius_weight_light.svg#only-light)
![Line charts in three panels, one per genome, with the change in gene F1 when Tiberius's weight in EVidenceModeler rises from 1, the default, to 2 and 3. A grey band marks plus or minus one point, and a dashed line marks Tiberius alone. On Fusarium graminearum gene F1 rises by 1.80 at weight 2 and 2.46 at weight 3; on Aspergillus nidulans by 0.81 and 0.97, inside the band; on Cryphonectria parasitica by 1.35 and 1.34.](../assets/benchmark/tiberius_weight_dark.svg#only-dark)

| | *F. graminearum* | *A. nidulans* | *C. parasitica* |
|---|---|---|---|
| Gene F1 at weight 1, the default | 72.82 | 54.32 | 45.29 |
| Gene F1, change at weight 2 | +1.80 | +0.81 | +1.35 |
| Gene F1, change at weight 3 | +2.46 | +0.97 | +1.34 |
| Exact-CDS F1, change at weight 2 | +2.11 | +0.82 | +1.03 |
| Exact-CDS F1, change at weight 3 | +2.87 | +0.97 | +0.93 |
| Protein-coding genes at weight 1, 2 and 3 | 11,651; 11,890; 12,558 | 10,014; 10,186; 10,297 | 10,766; 11,053; 11,481 |
| Final gene models identical to a Tiberius model, at weight 1, 2 and 3 | 91; 96; 99 % | 90; 95; 97 % | 90; 96; 98 % |

Both weights raised gene F1 on all three genomes, and exact-CDS F1 with it, but on *A. nidulans*
by less than 1 point: 0.81 at weight 2 and 0.97 at weight 3. By the rule fixed beforehand, the
weight stays 1. The changes are given to two decimals because one of them lies so close to the
line.

- **The gains are not noise.** The three runs of each weight differed by 0.01 point at most.
- **Weight 2 raised both sensitivity and precision** on all three genomes. Weight 3 added up to
  907 genes, and precision fell on *F. graminearum* and *C. parasitica*.
- **At weight 3 FunFlux comes close to Tiberius alone.** 97 to 99 % of the final gene models are
  then Tiberius's own, and gene F1 lies within 0.6 point of Tiberius alone.
- **What is not known** is how a higher weight would do on a species far from every species
  Tiberius was trained on, where Tiberius may be less accurate and the other gene finders may
  matter more. Weight 1 leaves them the most say.

## What to put in column 4 { #column-4 }

The advice comes from three finished ascomycete genomes, annotated with Tiberius on unless a row
says otherwise.

| Situation | Column 4 | Why |
|---|---|---|
| No stored model of your species exists, as for most new genomes | leave it empty | no stored model, at any distance, gave better final gene models on all three genomes |
| A stored model of your genus exists | leave it empty | the two same-genus models, tested on *A. nidulans* only, changed gene F1 by +0.1 and −0.1 |
| A stored model of your own species exists | either; the benchmark cannot settle it | own-species models gained 1.9 points on one genome and 0.1 on the other, and both may have been trained on the very genes scored |
| Training stops with fewer than 200 BUSCO models ([Gene prediction](../analysis/gene-prediction.md#augustus-model)) | a stored model of the same phylum | no stored model lost more than 1.3 points; the Basidiomycota models never raised gene F1 on these ascomycetes, and lost up to 5.7 points with Tiberius off. A genome that stops was not tested |
| Tiberius is switched off | leave it empty | stored models moved gene F1 by −5.7 to +2.7 points, and no distance helped on every genome; the own-species models gained 1.5 and 2.2 points, with the caveat above |
| Your fungus is not an ascomycete | leave it empty; untested | all three genomes are Ascomycota |
| `augustus_optimize` | leave it `false` | it changed gene F1 by 0.2 point at most, for about a quarter of an hour more per sample |

## Data, software and the score table { #data }

| Data | Accession |
|---|---|
| *F. graminearum* PH-1 genome and annotation | GCA_900044135.1 (assembly GZPH1RResV1) |
| *A. nidulans* FGSC A4 genome and annotation | GCF_000011425.1 (assembly ASM1142v1) |
| *C. parasitica* EP155 genome and annotation | GCF_011745365.1 (assembly Crypa2) |
| Column 3 for *F. graminearum*: *F. verticillioides* and *F. poae* proteins | GCF_000149555.1, GCF_019609905.1 |
| Column 3 for *A. nidulans*: *A. sydowii* and *A. versicolor* proteins | GCF_001890705.1, GCF_001890125.1 |
| Column 3 for *C. parasitica*: *Diaporthe citri* and *D. batatas* proteins | GCF_014595645.1, GCF_019321695.1 |
| funannotate database | Zenodo record 23265189, the snapshot FunFlux 2.1.0 to 2.3.0 use, with the 1,490 Swiss-Prot entries of the three species removed |

The runs used FunFlux 2.1.0 with funannotate 1.8.17, AUGUSTUS 3.5.0, Tiberius 1.1.8 with its
`fungi` model of 8 February 2026, and EVidenceModeler 1.1.1, on 24 threads. The scores came from
gffcompare 0.12.10 and BUSCO 6.0.0.

[Download the score table](../assets/benchmark/augustus_tiberius_scores.tsv): tab-separated, a
header line and one line for each of the 235 scored gene sets. Its columns:

| Column | Values |
|---|---|
| `species` | the genome |
| `gene_set` | `final gene models`, `AUGUSTUS alone`, `Tiberius alone`, or `reference annotation` (BUSCO completeness only) |
| `augustus` | `trained on the genome`, `trained and optimised`, a stored model, or `-` |
| `distance` | `default`, `own species`, `same genus`, `same class`, `other class`, `Basidiomycota`, `optimisation`, or `-` |
| `counts_for_verdict` | `yes`, `no (reported only)`, or `-` |
| `tiberius`, `tiberius_weight` | Tiberius `on` or `off`, and its weight in EVidenceModeler: `1`, `2`, `3`, or `-` |
| `seed` | EVidenceModeler's seed: `0`, `1`, `2`, `none`, or `-` |
| `made_by` | `full FunFlux run`, `full FunFlux run (a second or third one)`, `AUGUSTUS rerun in a copy of the default run`, `AUGUSTUS trained again in a copy of the default run`, `EVidenceModeler rerun`, `the gene finder's own predictions in the run`, or `the reference's own proteins` |
| `used_for` | `decision`, `noise`, `check of the copy-based runs`, `Tiberius weight test`, or `reported only` |
| `reference_genes` to `exact_CDS_F1` | the scores outside the BUSCO training genes: reference and FunFlux genes scored, reference genes matched, sensitivity, precision, gene F1 and exact-CDS F1 |
| `reference_genes_all` to `exact_CDS_F1_all` | the same counts and scores on all genes |
| `exon_F1_all`, `intron_chain_F1_all`, `locus_F1_all` | gffcompare's own F1 at the exon, intron-chain and locus levels, on all genes |
| `busco_complete_percent` | BUSCO completeness with `ascomycota_odb12`, for seed 0 only |
