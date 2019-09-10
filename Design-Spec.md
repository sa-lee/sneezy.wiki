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


  

