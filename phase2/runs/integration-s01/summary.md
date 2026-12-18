# Synthetic integration

All 50 tests passed in a fresh local checkout.
The suite included 12 data, 14 design, 10 model, 9 integration and 5 handoff tests.
Two runs gave identical metrics for 84 fits and identical hashes for 89 artifacts.
The fixture used 18 patients, 20 samples and 160 patches.
It tested nested draws at 0, 1, 2, 4, 8 and all 12 eligible patients.
No supervised method supports zero paired patients.
Changes to held-out RNA did not affect predictions.
The tests covered shuffled training labels, corruption, collisions and failed runs.

The MLP reached 500 iterations on an earlier continuous fixture.
The binary fixture passed with warnings as errors.
These checks establish no atlas benefit.
Resolve access, panel order and donor linkage before the proposed four-patient experiment.
