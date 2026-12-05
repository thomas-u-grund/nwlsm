# TODO nwlsm
See dev/DESIGN.md.
- Influence model, not yet done: the hierarchical version for several networks with random coefficients (Sweet and Adhikari 2020, section 5: shared tie intercept, positions per network, coefficients b_k ~ N(mu, s2) per network; needs a multi-network state in the plugin, in the minimum Kullback-Leibler fit, in `estat` and in the results), the paper's susceptibility indicator (section 7: X_ik = 0 if the distance of actor i to the nearest neighbour is in the top 25 per cent of all distances; the text does not say whether all pairwise or all nearest-neighbour distances, and the indicator changes with every position move), several outcome waves, a fixed intercept of the tie model (the paper fixes it at 2), binary or count outcomes (a contagion version, not a published method).
- Rebuild the Linux and Windows plugins by CI (push touching `native/`) and rerun the tests there: the plugin protocol is 6 and the worker team (condition variables) is new on both platforms.
- A dialog for `nwlsmselect`.
- Website and core integration (`nwintro` and command counts, `nwinstall`, `nwversion`) are a core release.
