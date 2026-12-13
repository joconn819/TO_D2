# ESO 80×40 cantilever · 32-update smoke

This CPU Serial NAND case exercises evolutionary structural optimization on an 80×40 Q1 plane-strain cantilever. The 32-update run reaches the 0.40 target volume and produces a binary field. Compliance rises from 1.431057 to 3.335579, so the run demonstrates bounded case execution and volume control rather than optimizer quality or convergence.

The process ran with one thread, a 1 GiB virtual-memory limit, and a 120 s wall limit. GNU `time -v` measured 68,736 KiB peak RSS and 2.74 s elapsed; machine `MemAvailable` changed from 25,464,852 KiB to 25,459,436 KiB during the run. The run stopped at its iteration limit, without a solid-only or independent response reanalysis.

The `serial/` directory contains the case, resolved settings, density field, history, solver trace, timing output, optimizer summary, full GNU time log, and resource/provenance record.
