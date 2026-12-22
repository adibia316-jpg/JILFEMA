# Feature-processing worker fix in JILFEMA 1.0.36

The error `Could not build the feature table: daemonic processes are not allowed to have children` was reproduced in a real Python daemon process. The launcher starts its Streamlit server with `multiprocessing.Process(..., daemon=True)`. The previous capability check excluded browser and frozen builds, but allowed an ordinary Python daemon server to offer parallel processing. Opening a feature-processing pool from that server fails before feature detection starts.

The shared capability check now also excludes daemon processes. Feature-table construction uses its existing sequential path. The file loop, error accounting and progress callbacks remain available. Target extraction uses the same capability check and cannot enter its process-pool path from a daemon server. Frozen and browser runtimes remain excluded. Supported regular Python processes can still use their process pool. The launcher lifecycle is unchanged.

This correction does not change peak detection, alignment, gap filling, integration or tolerance calculations. It changes how files are scheduled. Sequential processing may take longer.

Update and restart the app. In an older installation, set Files processed in parallel to 1 before building the feature table.

## Verification

The new regression test writes two small synthetic mzML files and processes them from actual spawned daemon and regular Python processes, with two workers requested. It compares detected feature tables and target chromatograms against sequential output, checks progress and errors, and verifies the runtime capability flag. Separate checks cover frozen and browser restrictions. The original implementation reproduced the exact reported assertion. Native Windows and macOS runtime validation remains outstanding.
