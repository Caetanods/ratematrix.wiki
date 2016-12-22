Tutorial for the 'ratematrix' package

Here we are going to setup the prior distributions, choose the starting state and run a Markov-chain Monte Carlo for the multivariate Brownian-motion model using a set of two or more continuous traits for the species and a phylogenetic tree. The objective of this model is to understand the patterns of evolutionary integration among traits. The evolutionary rate matrix (R) is a variance-covariance matrix that describes the evolutionary rate for each trait in the diagonal and the evolutionary covariance among each pair of traits in the off-diagonals.

With the R matrix we can simultaneously estimate the rate of evolution of each trait and the pattern of evolutionary correlation among the traits.

Before moving forward with the examples, make sure that you have the 'ratematrix' package installed. You need the package 'devtools' for that.
```
devtools::install_github("Caetanods/ratematrix")
```

In this example we will explore the evolution of head length and tail length of species of Anoles lizards distributed in the mainland and in the Caribbean islands.

First we load the package and the data.
```
library(ratematrix)
```