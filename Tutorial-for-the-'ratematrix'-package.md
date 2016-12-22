Here we are going to setup prior distributions, choose the starting state of the chain and run a Bayesian estimate using Markov-chain Monte Carlo for the multivariate Brownian-motion model. The objective of the model is to understand the patterns of evolutionary integration among traits. This model has two parameters, the evolutionary rate matrix (R) and a vector of root values for the traits. The evolutionary rate matrix (R) is a variance-covariance matrix that describes the evolutionary rate for each trait in the diagonal and the evolutionary covariance among each pair of traits in the off-diagonals.

With the R matrix we can simultaneously estimate the rate of evolution for each trait and the pattern of evolutionary correlation among traits. Furthermore, our Bayesian implementation also make it possible to incorporate uncertainty related to phylogenetic reconstruction and stochastic mapping of the rate regimes. This tutorial will also cover this topics.

Before moving forward with the examples, make sure that you have the 'ratematrix' R package installed. You need the package 'devtools' for that.
```
devtools::install_github("Caetanods/ratematrix")
```

In this example we will explore the evolution of head length and tail length among species of _Anolis_ lizards distributed in the mainland and in the Caribbean islands. We will test whether there is a change in the evolutionary correlation between head and tail length and the transition from the mainland to the Caribbean islands.

First we load the package and the data.
```
library(ratematrix)
data(anoles)
```

In order to plot the phylogenetic tree and see the distribution of the mainland and island anole species we need to load the 'phytools' package.
```
library(phytools)
cols <- setNames(c("tan3","aquamarine3"),c("mainland","island"))
plotSimmap(tree=anoles$phy, colors=cols, fsize=0.6, lwd=3)
```
![Phylogeny of anole species. Islands lineages showed in 'aquamarine' and mainland species in 'brown'.](https://github.com/Caetanods/ratematrix/raw/master/wiki_images/phy_map_anoles.png)

Most species in this tree 