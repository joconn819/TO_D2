# Two-load cantilever optimized-field reference

This archive contains the fixed case, the 20-update CPU Serial optimization summary/history and residual trace, the resolved settings, exported Float32 density VTU and decoded density JSON, plus independent sparse FEM comparisons for both the uniform initial field and optimized field. The solver evaluates the two load cases separately and reports their compliances, free residuals, applied forces, support reactions, force balance, and weighted mean.

The optimized density comparison is a numerical cross-check of the same discrete 24×12 problem. The run stopped at its fixed update cap, so it is not convergence evidence or a published benchmark reproduction. The raw VTU is included so the density parsing and independent calculation can be repeated.
