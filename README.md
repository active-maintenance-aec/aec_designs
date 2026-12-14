# Design declarations

Alexander Coppock's experiments, each declared and diagnosed in [DeclareDesign](https://declaredesign.org).

**The pages are at <https://active-maintenance-aec.github.io/aec_designs/>**, one per paper, linked from each paper's page at [alexandercoppock.com](https://alexandercoppock.com).

Each page declares every experiment in the paper as a design: a model (a full schedule of potential outcomes for the realized sample, completed under several explicit accounts of the missing outcomes), the inquiry, the data strategy (the assignment procedure actually used, re-run on the realized sample), and the answer strategy (the published estimators). The diagnosis says how the design performs under each model, and the redesign says what a follow-up experiment would need.

The imputation functions are in [DeclareDesignTools](https://github.com/DeclareDesign/DeclareDesignTools). The replication data each study reads come from the paper's own replication archive, maintained at [active-maintenance-aec](https://github.com/active-maintenance-aec).

## Layout

- `papers/<paper_id>.qmd`: one page per paper, rendered from committed outputs, so a render never reruns a diagnosis.
- `studies/<paper_id>_study_<k>/`: `design.R` (the declaration), the diagnosis and variation scripts, and `output/`.
- `docs/`: the rendered site, served by GitHub Pages.
