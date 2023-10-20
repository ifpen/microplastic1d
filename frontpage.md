---
# File metadata may be provided as frontmatter YAML
title: 1D Mcroplastic and sediment transport model
subtitle: A test of a simple transport law for microplastic in fluvial systems
description: A notebook to test a method for integrating microplastics within landscape evolution models
date: 2023-10-20
tags:
  - Shallow water equations
  - Sediment transport
thumbnail: public/thumbnail.png
---



The notebook explores if we can include microplastic transport within a model that solves for the shallow water equations using the diffusive-wave approximation and an algorithm similar to the finite difference algorithm developed by [Bates et al. (2010)](https://doi.org/10.1016/j.jhydrol.2010.03.027). We assume microplastic transport can be approximated to be similar to a small sediment particle. We therefore apply the Meyer-Peter -- Muller empirical law by applying the hiding function of [Waldschläger
 and Schüttrumpf (2019)](https://pubs.acs.org/doi/full/10.1021/acs.est.9b05394), and assuming that the transport coefficeint is the same as that observed for sediments. The aim of the notebook and accompaning sensitivity tests is to explore under what numerical limits the system of equations hold.