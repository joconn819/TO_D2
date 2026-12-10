# BESO small-grid quality screen archive

This directory contains the 64×32 and 128×64 CPU Serial comparison runs described in [`benchmarks/beso-small-quality-screen.md`](../../../../benchmarks/beso-small-quality-screen.md). Each method subdirectory stores its reproducible case, resolved settings, objective history, linear-solve residual trace, timing, optimization summary, and density VTU. The connected BESO base-radius run at 128×64 also stores its GNU time record.

Run [`tools/render_beso_quality_screen.py`](../../../../tools/render_beso_quality_screen.py) from the repository root to regenerate `comparison.svg` and `topology-metrics.json` for either grid. The SVGs show the actual density values: binary BESO fields and continuous OC/MMA fields use the same zero-to-one color scale.
