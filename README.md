gLike
========

Genealogical Likelihood (gLike) is a maximum likelihood method to infer the demographic history
of given populations that best explains the observed genealogical relationships between sample haplotypes. 
This is, to our knowledge, the first attempt to infer all types of parameters
(split times, admixture times and proportions, migration rates) in a complex demography model under a unified framework.


Update [v1.1 – RELEASE DATE] Bug fix: coalescence term under population growth
------------

**Fixed in the `main` branch on [MERGE DATE] and in release v1.1 (released on [RELEASE DATE]). Release v1.0 and copies of the `main` branch obtained before [MERGE DATE] contain this bug; please update.**

Before the release of v1.0 a bug was unfortunately introduced that inadvertently calculated the coalescence term measuring time from 0 instead of from the start of the epoch, impacting the likelihood calculation.
The bug tends to bias the estimates of models with population growth. The size of the effect depends on the model: it is larger the higher the growth rate, the older the start of the growing phase, and the more coalescences fall within it (e.g. more sampled haplotypes). In a modified American admixture model from the stdpopsim catalog ([`AmericanAdmixture_4B18`](https://popsim-consortium.github.io/stdpopsim-docs/stable/catalog.html#sec_catalog_homsap_models_americanadmixture_4b18), but without continuous migration rates), the mean relative error across the 15 parameters was 0.95 ± 0.35 before the bug fix, and decreased to 0.18 ± 0.07 after the bug fix (mean ± SD across 20 simulated replicates, each with 20 independent trees from 1,000 haplotypes).


Installation
------------

download the package and install from local:

    git clone https://github.com/Ephraim-usc/glike.git
    
    python3 -m pip install ./glike

There are three pre-requisite packages: `tskit`, `numpy` and `scipy`.
Because glike contains a C extension module, a proper C environment is required.


Tutorial
------------

In the following sections, we introduce the API of the gLike model.

For an intuitive understanding of how gLike works, see a simple [tutorial](./tutorial.md) that walks though a toy example.

Find in [paper scripts](./paper/) codes for reproducing the figures (including Fastsimcoal2 experiments) in the paper.

Full likelihood of genealogical trees
------------

Core functionality

    logp = glike.glike_trees(trees, demo, samples, kappa, prune, n_workers)
    
Where `trees` is any enumerable that contains `tskit.Tree` objects.
Note that it is the user's duty to manually pick out trees that are selective neutral and independent, and to wrap them in a list or other iterable objects.
A `tskit.TreeSequence` object is not directly iterable and thus not a legitimate input. 
Although calling `ts.trees()` to enumerate all trees in the `tskit.TreeSequence` would work grammatically, it is not recommended in most cases, since neighboring trees are generally not independent from each other. 

`demo` is a `glike.Demo` object, representing the hypothesized demography. It may be created manually (see the following section) or from provided models in `models.py`.

`samples` is a `dict` object that contains `sample:pop` pairs, which specifies which sample is collected from which population.
The population can be identified either by an integer representing the population index or a string denoting the population name.
For example, `{4:2, 13:"A"}` means that lineage 4 is in the second population (at time `tree.time(4)`), and lineage 13 is in the population named A (at time `tree.time(13)`).
In essense, the parameter `samples` restricts the graph of states (GOS) to contain only states that are compatible with these known population identities.
Although rarely useful, inner nodes in the genealogical trees may also be included in `samples`.
Lineages not mentioned in the dictionary are considered potentially from any available population at the time of the sample.
The default is an empty dictionary.

`kappa` is an integer that controls the maximum number of connections between layers (see the paper for a more technical explanation). 
It effectively controls the trade-off between accuracy and computational cost.
The default value is 10000. Experiments in the paper were conducted with this default value.

`prune` is a float number between 0 and 1, that specifies the proportion of discarding low likelihood trees.
Enabling this feature often reduces noise when dealing with reconstructed trees.
The default is 0.0, meaning that all trees are preserved. 

`n_workers` is an integer that controls tree-level parallelization, the trees are independently evaluated across multiple CPU processes.
Because the trees are evaluated independently, the workload scales naturally with the number of trees: to fully parallelize the computation, request as many CPUs as there are trees.
Leave `n_workers` at its default value of `-1` and the program automatically uses all available CPUs.
Setting `n_workers = 1` forces sequential evaluation, which is useful for debugging or when running inside an environment that already manages parallelism.

This function returns the log probability that such genealogical trees are generated under the hypothesized demography.


Demography customization
------------

Different from population-based languages to describe a demography (such as in `msprime`), gLike represents a demography as a series of phases (or intervals) going backward in time.
These phases are gapless in between, ensuring they collectively represent a complete history.
Each phase contains a certain number of populations, which can vary between phases.
At the transition from one phase to the next, a migration matrix defines the probabilities of lineages moving from one population to another.

A demography object is initialized with

    demo = glike.Demo()

And a number of phases are added into this Demography

    demo.add_phase(phase)

A phase is created by

    phase = glike.Phase(t, t_end, ns, grs, P, populations)

Where `t` is the starting (most recent) time in generations. `t_end` is the ending (most ancient) time in generations. It is required that `t_end` is greater than `t`. 

`ns` is the 1D array of coalescent rates at the start of the phase (at time `t`). 

`grs` is the 1D array of growth rates (a positive growth rate means the population size is growing forward in time, or equivalently, the coalescent rate is growing backward in time). The default is a vector of all zeros, meaning all populations have constant sizes during this phase.

`P` is the 2D array of migration matrix at the beginning of this phase, where `P[i, j]` means the probability of a lineage from the `i`-th population (in the previous phase) to migrate into the `j`-th population in the current phase. The default is an identity matrix, meaning that no migration happens between population. Note that `P` must be provided if this phase has a different number of popuations than the previous phase.

`populations` is the 1D array of population names, this is only useful for visualizing the demography or conveniently assigning population identities to samples. If not provided, alphabatical names (A, B, C, ...) would be automatically given to populations. 

Only `t`, `t_end` and `ns` are required, other arguments are optional. The number of populations in this phase should be consistent among parameters, so it is required that

    len(ns) == len(grs) == P.shape[1] == len(populations)

When adding new phases into a demogrpahy, the times and dimensions should match. Specifically, if the last added phase is `phases[i]`, and we are trying to add another phase `phases[i+1]`, then it is required that 

    phases[i].t_end == phases[i+1].t
    phases[i].P.shape[1] == phases[i+1].P.shape[0]

We recommend adding phases until `np.inf` for safety, although for gLike's purpose it suffices if the demography covers the oldest lineage in the input trees. 

The resulting demography can be visualized by

    demo.print()


Demography parameter estimation
------------

gLike provides a function `maximize` that mimics the popular `scipy.optimize.minimize` function, but has been made convenient for optimizing demographic parameters.

    x, logp = glike.maximize(fun, x0, bounds = bounds)

`fun` is the objective funciton that is called in the `fun(**x)` way, note that `x` must contain all parameters that `fun` does not have a default value.

`x0` is a `dict` object that contains the intial values represented as `param:value` pairs, where `param` is the name of the parameter (of type `str`), and `value` is the value (of type `float`).

`bounds` is a list of 2-tuples, of the same length as `x0`, where each tuple contains the lower and upper bound of the parameter. Specifically, it is a list of tuples `(low, high)` where `low` and `high` could be a number or a string expression including names of the parameters (which will be evaluated at runtime by `eval()`). For example, 

    x0 = {"t1":25, "t2":50, "t3":75]
    bounds = [(0, "t2"), ("t1", "t3"), ("t2", 100)]

Means that three parameters are being estimated, with names `t1`, `t2` and `t3`. Their initial values are `25`, `50` and `75`, respectively. 
The boundary conditions require that `0 < t1 < t2 < t3 < 100`.
Empirically, if the output parameters take values very close to the lower or upper limits, it's likely that the estimation is stuck in a local optimal, or the proposed model is not well compatible with the genealogical trees. If that's the case, it's suggested to try other initial values or demography models.

The wrapper function `fun` for estimating demographic parameters can usually be constructed like:

    def func(...):
      demo = glike.Demography()
      # add Phases that depend on the parameters
      # define samples if needed
      return glike.glike_trees(trees, demo, samples, kappa, prune)


Miscellaneous utilities
------------

gLike provides some functionalities that may be helpful to some users.
For example, a `glike.Demo` object can be converted to an `msprime.Demography` object through the `glike.demo_to_demography()` function.

    demography = glike.demo_to_demography(demo)

Here `demo` is a `glike.Demo` object, and the returned `demography` is an `msprime.Demography` object.
Because in the general case, a non-sparse migration matrix cannot be represented as a set of admixtures and/or splits, the migrations in the msprime demography are constructed purely by `msprime.Demography.add_mass_migration()`.

The coalescence distribution of a demography is often of interest to researchers. 
Therefore, gLike provides several tools to conveniently study coalescent event times.
The basic function is `glike.get_coals()`, which computes the coalescent times of a genealogical tree.

    coals = glike.get_coals(tree)

Where `tree` is an `msprime.Tree` object. The returned object is an 1D array of length `tree.num_samples()-1`, representing the coalescent times in ascending order.

More often the coalescence distribution of a list of trees is directly useful.

    coals = glike.get_coals_trees(trees)

Where `tree` is a list of `msprime.Tree` objects that have the same number of samples. The returned object is an 2D array of shape `len(trees) x trees[0].num_samples()-1`, where each row is the coalescent times of a genealogical tree in ascending order.

The expected coalescence distribution of a demography may be approximated by simulation.

    coals = glike.get_coals_demo(demo, samples_msprime, sims)

Where `demo` is a `glike.Demo` object, `samples_msprime` is a dict that is directly used by `msprime.sim_ancestry()`, and `sims` is the number of simulations. This is a simple wrapper function around existing utilities, defined as:

    def get_coals_demo(demo, samples_msprime, sims = 10000):
      import msprime
      demography = demo_to_demography(demo)
      trees = [msprime.sim_ancestry(samples_msprime, sequence_length = 1, demography = demography, ploidy = 1).first() for _ in range(sims)]
      return get_coals_trees(trees)

The coalescence distributions can be visualized conveniently:

    glike.plot_coalescent_distribution(ax, list_of_coals, names)

Where `ax` is an `matplotlib.axes._axes.Axes` object on which to plot the data. 
`list_of_coals` is a list of 2D arrays, each may be generated by `glike.get_coals_trees` or `glike.get_coals_demo`.
`names` is a list of the names of the demographies to be mentioned in the legend, it must have the same length as `list_of_coals`.
See [tutorial](./tutorial.md) for some simple use cases of this function.


Runtime considerations
------------

The computational time and memory cost for a gLike evaluation of a tree depends on the number of states and the number of connections between states, or, in the language of graph theory, the number of vertices and edges of the GOS. We note that there is not an intuitive way to predict the runtime of gLike on different demographic models (see the paper for a detailed discussion). In our experience, the following guidelines may be helpful:

(1) always simulate data and test gLike on true parameters to make sure the runtime is acceptable

(2) moving demographic events to the more recent times generally increases the number of states, because more lineages will be involved

(3) number of ancestral populations increase the number of states in an exponential manner

(4) samples from ancestral populations help determine population identities of lineages from admixed samples, therefore effectively reducing the number of states.

(5) adjust the parameter `kappa` to achieve a balance between accuracy and computational cost.


Changelog
------------

### [v1.1] – RELEASE DATE – bug fix and new feature

- Fixed a bug that calculated the coalescence term measuring time from 0 instead of from the start of an epoch, impacting the likelihood calculation and biasing the estimates of models with population growth.
  In a modified American admixture model from the stdpopsim catalog ([`AmericanAdmixture_4B18`](https://popsim-consortium.github.io/stdpopsim-docs/stable/catalog.html#sec_catalog_homsap_models_americanadmixture_4b18), but without continuous migration rates), the mean relative error across the 15 parameters was 0.95 ± 0.35 before the bug fix, and decreased to 0.18 ± 0.07 after the bug fix (mean ± SD across 20 simulated replicates, each with 20 independent trees from 1,000 haplotypes).
- Added tree-level parallelization: `glike_trees()` has a new `n_workers` argument that evaluates the trees in parallel across CPU processes.
  The default, `-1`, uses all available CPUs; set `n_workers = 1` for the sequential evaluation of v1.0.

### [v1.0] – 2025-01-20

The first formal release of the gLike program.


About this project
-------------

This project is introduced [here](https://www.biorxiv.org/content/10.1101/2023.10.10.561787v1).

If you are interested in knowing more, please let us know. Email the author: fcq1116@gmail.com
