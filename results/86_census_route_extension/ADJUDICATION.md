# Stage 86 adjudication: does any record the new route returned occupy a claim's framing?

Written 2026-12-01, after `CENSUS_ROUTE_EXTENSION.json`. The stage itself does not adjudicate;
whether a record occupies a claim's framing is a reading against the record, and this file is that
reading. The artifact is unchanged.

## The route is admissible

OpenAlex returned all three planted positive controls by DOI (Picard 2021, Li 2022, Jagdhuber
2020). Under the declared bar its negative findings are admissible.

## The claims at risk

Two claims carried **NO PRIOR ART FOUND** in the earlier verdict and are the only ones a new route
could overturn: **A4**, the oracle bound on an achievable allocation gain, and **A5**, reporting
the total feature budget and its allocation rule as a benchmarking convention.

## The reading

**No record returned on this route occupies A4 or A5.** The three nearest are named here so a
reader can check the judgement rather than take it:

| Record | Why it does not occupy the framing |
|---|---|
| *A Reproducible and Unified Benchmark of Deep Learning Feature Selection Across Simulations and Multi-Omics datasets*, preprint 2026, doi 10.21203/rs.3.rs-8390237/v1 | Benchmarks selectors against each other at a budget it fixes. The budget is a setting of the benchmark, not its subject, and no allocation rule across layers is compared. |
| *A Leakage-Controlled Benchmark of Metaheuristic Multi-Omics Feature Selection for Reconstructing TCGA Molecular Subtypes in Endometrial Cancer*, Cancers 2026, doi 10.3390/cancers18203353 | Asks which metaheuristic selector reconstructs subtypes best under leakage control. Nearest in field of any record returned, and still a different question: the per-layer share of a fixed total is not a variable there. |
| *What makes vertical federated learning work with thirteen samples? A controlled benchmark on coral thermal-stress multi-omics*, arXiv 2026, doi 10.48550/arxiv.2601.00050 | A sample-size and federation study outside human oncology. No budget allocation across layers. |

For A1, A2, A3, A6 and A7, all already **PARTIAL**, the route returned nothing that would move them
to PUBLISHED: the counts are large because the queries are broad, and the top-ranked records are
reviews and applications rather than measurements of a budget convention.

## Verdict

**The earlier census verdict stands unchanged**: 0 published, 5 partial, 2 no prior art found, with
the headline framing occupied by the August 2026 preprint already on record. One route is added to
the census's reach. Five remain unreachable and are now recorded with the reason for each, DBLP
with the response it actually gave.
