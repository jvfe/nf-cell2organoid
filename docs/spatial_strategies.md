# Bringing spatial data into the communication scoring

Discussion only, written 2026-10-22. Nothing in the pipeline is changed by this document. The idea
comes from Iguaracy: score communication between cells that are close in tissue higher than
communication between cells that are far apart. We have Visium data, so a trial run is possible once
scripts 00 to 04 have run without it.

## What we have

- Pranzatelli's Visium sections: 24 blocks, labelled normal, Sjögren's syndrome and
  immune-system-disorder, from the collection behind the GZMK CD8 study (PMID 38196575). Spots are
  55 µm, so each holds several cells of mixed types. Per-spot programme and lineage marker scores
  already exist (`scripts/cluster/score_visium.R`, `results/visium_scores/`, notebook 10).
- No spatial data at single-cell resolution, and no Visium for sicca or for the Xiang and Nayar
  cohorts. Any spatial prior therefore comes from one cohort and two tissue states.
- The single-cell side: the per-condition h5ad files with the 16 coarse cell types.

The consequence of the spot size is that "distance between cells" has to be defined at the level
of cell-type pairs or of spot neighbourhoods, never per cell.

## Where the score can take a spatial term

Script 00 computes, for a ligand L sent by cell type A and a receptor R on cell type B,

    score(A, L, B, R) = S(L, A) x D(R, B) / sum over B' of D(R, B')

with S the detection-aware supply, D the demand, and the sum running over every cell type that
carries the receptor and competes for the ligand. Saturation then caps the inflow per receptor,
the evidence tier reweights the score, and the permutation null (cell-type labels shuffled) gives
q values on the unweighted score. There are three places where proximity P(A, B) can enter.

1. **The competition denominator.** Only neighbours compete for a ligand:
   `score = S x D_B x P_AB / sum over B' of D_B' x P_AB'`. A distant receiver no longer dilutes a
   ligand that is consumed locally. This changes the scores themselves, so the null must be
   recomputed with the same weights.
2. **A multiplicative factor on the final score**, the way the evidence tier already works
   (CHANGE 5 in the script): the null stays on the unweighted score, and proximity only reorders
   the significant pairs. This is the least invasive change and keeps the statistics as they are.
3. **The null itself.** Permute cell-type positions across spots inside each block instead of
   shuffling labels across cells. A pair is then called when sender and receiver are more
   co-located than expected given the block's composition. This is the only version that tests a
   spatial claim rather than weighting by one.

## Four ways to build the proximity term

### Strategy A: co-localisation prior from deconvolution

Deconvolve each block with cell2location (PMID 35027729) using our annotated gland object as the
reference, which yields the abundance of the 16 types per spot. P(A, B) is then the
co-abundance of A and B across spots and their immediate neighbours, computed per block and
averaged within each tissue state. Squidpy's neighbourhood enrichment on the dominant label per
spot (PMID 35102346) is a cheaper version of the same quantity.

Fits the pipeline directly, because the model is already written at the cell-type level. The
weakness is that co-abundance measures where types live together, not whether they touch, and in
inflamed glands it is dominated by the presence of immune foci, so immune-immune pairs would be
inflated in Sjögren's blocks for a reason that has nothing to do with signalling.

### Strategy B: distance decay by ligand class

The database already carries `annotation_primary_category`. Contact and matrix pairs
(`cell_cell_contact`, `ecm_receptor`) only make sense when sender and receiver share a spot or
are in adjacent spots. Secreted signals decay with distance, so a kernel such as exp(-d / lambda)
with lambda of one to two spot widths applies (the pipeline uses 1 spot, cut at 2.5 spots). Hormone
pairs get no spatial constraint at all; neurotransmitter pairs are treated as contact (synaptic or
local spillover range). P then becomes a class-specific co-occurrence at the class's radius. This is
the logic COMMOT uses with optimal transport and per-ligand distance limits (PMID 36690742), and
what LIANA+ offers through its local bivariate metrics (PMID 39223377). It is the most faithful
to "closer cells score higher", and the class annotation makes it cheap to add on top of A.

### Strategy C: scoring per spot neighbourhood, then aggregating

Run the model inside each Visium neighbourhood: the single-cell data supply the per-type ligand
and receptor expression, the deconvolved spot supplies the local abundance that replaces the
global abundance term, and competition is resolved among the types present in the neighbourhood
only. The condition-level score is the sum over neighbourhoods. This produces a spatially
resolved communication map as a by-product and is closest to what Iguaracy described. It is also
the most work, since it reorganises script 00's loop, and it inherits every deconvolution error.
SpaTalk (PMID 35908020) and stLearn (PMID 38007580) implement related spot-level schemes.

### Strategy D: a spatial support flag after the fact

Keep script 00 untouched. For every high-confidence pair, ask in each block whether spots
expressing the ligand lie next to spots expressing the receptor more often than a spot
permutation predicts, and record the fraction of blocks that support the pair. The flag travels
with the edge into script 06, where the communication table is already filtered by the networks,
and can be used there as a second filter or as a weight. NICHES works with this kind of
neighbour-level ligand-receptor product (PMID 36458905). This is the trial run I would start
with: nothing in the method moves, and it answers the first question we need answered, which is
how much of the gland's inferred communication is local at all.

## Points specific to our data

- Sicca has no Visium. A prior built from normal blocks is not a sicca prior, and a prior built
  from Sjögren's blocks would carry the foci. Any spatially weighted run therefore needs the same
  prior applied to both conditions, or the prior enters only as a flag (Strategy D).
- Autocrine pairs have P = 1 by definition. The intracellular-signalling pairs the script keeps
  within a cell type are unaffected.
- Mixed spots make contact pairs ambiguous: two types in one spot may or may not touch. Strategy B
  should treat same-spot co-occurrence as the strongest evidence available, not as proof.
- Block numbers per tissue state are small, so the per-block variability of P must be carried
  (median and spread across blocks), not a single pooled value.

## Suggested order, when the time comes

1. Strategy D on the sicca and Sjögren's high-confidence tables, using the existing per-spot
   scores and a cell2location run on the 24 blocks.
2. Strategy A as the multiplicative factor (entry point 2), which reorders the receptor ranking
   of script 01 and the seeds of script 04 without touching the null.
3. Strategy B layered on A, since the class annotation is already in the database.
4. Strategy C only if the first three show that locality changes the receptor ranking enough to
   matter for the networks.

PubMed was used to verify the tool references above:
- https://pubmed.ncbi.nlm.nih.gov/38196575/
- https://pubmed.ncbi.nlm.nih.gov/35027729/
- https://pubmed.ncbi.nlm.nih.gov/35102346/
- https://pubmed.ncbi.nlm.nih.gov/36690742/
- https://pubmed.ncbi.nlm.nih.gov/39223377/
- https://pubmed.ncbi.nlm.nih.gov/35908020/
- https://pubmed.ncbi.nlm.nih.gov/38007580/
- https://pubmed.ncbi.nlm.nih.gov/36458905/
