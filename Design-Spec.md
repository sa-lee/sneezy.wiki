## Goals

* Use tours and diagnostics to better understand embedding methods

* Provide a unified programming interface to embeddings + and estimation of nearest neighbors?

* Provide a visual interface to understanding embeddings and their context
 
## Assumptions

We assume that most users are interested in clusters formed by an NLE and the trade-off between
local and global structure in their data. 


## Workflow / API

We provide some pseudo code, for an idealised workflow below

```r
# set up data structure
my_te <- TourExperiment(my_dataset)
# add an embedding
my_te <- embed_linear(my_te, k = 50, .engine = pca_exact())
# add neighours
my_te <- extract_neighors(my_te, from = "pca_exact", k = 30, .engine = knn())
# add a non-linear embedding
my_te <- embed_nonlinear(my_te, from = "pca_exact", k = 2, .engine = tsne_exact())
# compute a tour
my_te <- extract_basis(my_te, from = "pca_exact", .engine = grand_tour())
```
Of course these steps are interchangeable depending on the end goal.

If the goal is visualisation, then one would simply run the `sneezy` app

```
sneezy(my_te)
```
The advantage of using the `TourExperiment` is that any vis method is now avaialble from
the thousands of single-cell packages. 

If the goal is diagnostics then we provide the following API


```
preserved_embedder(my_te, from, to, neighbors)
```
Generates a distance preservation plot/check

```
# row subsample methods
lineup_embedder(my_te, from = "tsne_exact", start = , R = 20, .parallel =)
diagnose_embedder(my_te, from = "tsne_exact", .stat = , R = 20, .parallel = )
```
The first function provides, the ability to produce a line up like plot for looking at the
stability of an embedding using R replicates in parallel. The second provides 

```
# column subsample methods
smooth_embedder(my_te)
```
Need more thinking on this. 

## Generics

TourExperiment constructor is generic.
All the embedding, basis and neighbor functions are generic and methods
are provided for the `.engine` argument. 


## Functions

Generators for `*Param` classes to perform an embedding (i.e. `pca_exact()`, `tsne_exact()`)
and other engines for nearest neighbors. 

The application and embedder checks, and statistics to compute are plain functions. 

## Classes

### TourExperiment

This is a `SingleCellExperiment` object with two additional slots, called basisSets and neighborSets. 
The first is a lost of bases computed from a tour, the second is a set of neighbours that corresponds to estimation of nearest neighbors. 

This representation allows for 

1. Multiple tours to be constructed on either the assay or reducedDims slots
2. Likewise multiple neighborhoods can be constructed via estimation on the reducedDims slots.
3. Already use the methods available in other packages for performing embeddings

Per the contract of the `SingleCellExperiment` we don't differentiate between non-linear and linear embeddings.

### NonLinearEmbeddingParam

This is a virtual class based on the design implemented in BiocSingular. It allows us to create new classes to
specify parameter combinations for different embedding algorithms like `t-SNE`. It's an object based callback.

### TourPathParam

This is `setOldClass("tour_path")` from the `tourr` package. Works in similar way to the the NLEparam

### EmbeddingMatrix

This extends/generalises the LinearEmbeddingMatrix class from SingleCellExperiment. Mainly used so we can store call information from running an embedding method. 



# An alternative GUI workflow design from 

This contains some really interesting ideas that I think could be adapted to t-SNE/UMAP. Note that this work was in the context of MDS and with the ability to modify the optimisation live. Of main interest are the thoughts around group selections and anchoring.


> 1. Launch with dissimilarity data (an N×Nmatrix), multivariate data (an N×dmatrix),or graph data (a list of integer pairs, possibly with weights) to perform, respectively, proximity analysis, dimension reduction, or graph layout. Provide an initial configuration, or else a random configuration is generated automatically.
> 2. Select one of the four scaling methods (default: metric distance scaling).
> 3. Choose a configuration dimension (default: 3).
> 4. Initiate optimization (“Run MDS”) and watch the animation of the configuration and the progression of the Stress or Strain value.  When the shape of the configuration stops changing, slow the optimization down by lowering the step size interactively. Fi-nally, stop the optimization (toggle “Run MDS”). There is no automatic convergence criterion, and optimization does not stop on its own.
> 5. Examine the shape of the optimized configuration: Ifk= 2, a plain X-Y scatterplot will do. If k= 3, use 3-D rotations, and if k >3, use the grand tour.8
Interpret the configuration: Assuming informative object labels were provided with the input data, search the configuration by labeling points. If covariates are available, interpretation can be further aided by linked color or glyph brushing between covariate views and configuration views.  As this is only a tentative search for interpretable structure, one should use transient (as opposed to persistent) brushing.
> 6. Enhance the configuration: After acquiring a degree of familiarity with the configuration, use persistent brushing to permanently characterize subsets of interest. Enhance the configuration further by persistently labeling interesting points. Finally, enhance the overall perception of shape by connecting selected pairs of nearby points with lines and coloring the lines.
> 7. Turn optimization back on and leave it continually running. Observe the response to–experimenting with various transformation parameters,–subsetting objects,–subsetting dissimilarities,–weighting dissimilarities,–manually moving points and groups of points, and–perturbing the configuration or restarting from random configurations.
> 8. Stop optimization and perform diagnostics in a separate window that shows among other things a “Shepard plot” of the transformed dissimilarities and the fitted distances   

Of most interest are points 6-8. In particular, the following workflow mentioned in the paper explains different types of selections 

### Random
> Random selection of dissimilarities with a user-selected probabilityαis another way to investigate the stability of configurations. By repeatedly triggering this feature while optimization is continuously running, users obtain a sense of how (un)stable the configuration is under random removal of dissimilarities. In our experience classical scaling does not respond well to the removal of even a small fraction of distances. Distance scaling is considerably more robust in this regard. 

### Grouped
>Group-based selection of dissimilarities constitutes an extremely powerful tool for MDS. Groups of objects can be defined in input files by color and/or glyph attributes, or they can be generated interactively with brushing operations on configuration points. The following are the operations we implemented:
•Subsetting objects:Remove some objects and scale the remaining objects. Removal is achieved by simply hiding groups. It is a common experience that subsets often reveal new structure when freed from constraints imposed by the whole dataset. For example, the circular structure of the digits in the Morse code data becomes fully visible only when the digits are scaled separately (Buja and Swayne 2002).

## within groups
> •Within-groups scaling:Remove the dissimilarities that cross groups.  This option can be useful not only for finding but also comparing group-internal structure. We therefore found this option somewhat more powerful than the previous one. 
> —Within-groups scaling has slightly different behavior in classical and distance scaling:In classical scaling the groups are linked to each other by a common origin, but otherwise they are scaled independently.  In distance scaling the groups can be moved independently of each other. — We note also that nonmetric scaling always introduce sa certain dependence between groups because the isotonic transformation is obtained for the pooled within-groups dissimilarities, not for each group separately.

#### between
> •Between-groups scaling:Remove the dissimilarities within the groups. Between-groups scaling with two groups is called multidimensional unfolding (see, for example,Borg and Groenen 1997, chapter 14). The case of only two groups is the most prone to degeneracies because it removes the most dissimilarities. The more groups there are, the more dissimilarities are retained and hence stability is gained.

#### anchoring

> •Anchored scaling: The objects are divided into two subsets, which we call the set ofanchors and the set of floaters. We scale the floaters by only using their dissimilarities with regard to the anchors. Therefore, floaters do not affect each other, and the anchors affect the floaters but not vice versa. The configuration of the anchors is dealt with in one of two ways:–Fixed anchors:The anchors have a priori coordinates that determine their con-figuration.  Such coordinates can be entered in an initial position file, or they18
are obtained from previous configurations by manually moving the anchor points(with mouse dragging).–Scaled anchors:The anchors have dissimilarities also, hence configurations for the anchors can be found by subjecting them to regular scaling. Internally scaling the anchors and externally scaling the floaters with regard to the anchors can be done in a single optimization (Section 6.2).

The idea of perturbing distances (or the nearest neighbor graph) is quite interesting and think that it could be applied directly to this work. 