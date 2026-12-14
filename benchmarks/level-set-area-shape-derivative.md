# 2D level-set area derivative and volume control

The geometry utility now evaluates the first shape derivative of enclosed area for an outward normal speed sampled at the level-set nodes. It bilinearly interpolates the speed to the checked piecewise-linear boundary and integrates `V_n ds`. An explicit step uses `phi_new = phi - dt*(V_n - lambda)`; a scalar correction `lambda` is selected by bisection so the deterministic midpoint area estimator matches a requested target.

On a reinitialized 65×65 sampled circle with radius 0.57, constant outward speed 0.7 gives a boundary integral of 2.50608. A centered finite difference at `dt=0.004` gives 2.51150, for 0.216% relative error. A nonuniform speed `0.8 + 0.35 x - 0.2 y` with `dt=0.02` uses correction speed `lambda=0.795589`; the sampled area remains 1.02008 and the updated field retains 148 valid interface segments.

This checks the derivative of geometric area and a scalar volume-control update. It does not differentiate a heat or elasticity response, choose a design update from a PDE objective, or test an evolution sequence. The area estimator is midpoint-sampled, so correction accuracy is bounded by its sampling resolution.

Reproduce with `python3 tools/cmake_build.py build/repo-serial --target test_levelset_evolution2d --parallel 1` and `ctest --test-dir build/repo-serial -R '^levelset_evolution2d$' --output-on-failure`.
