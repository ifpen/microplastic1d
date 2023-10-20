---
# File metadata may be provided as frontmatter YAML
title: 1D Microplastic and sediment transport model
subtitle: A test of a simple transport law for microplastic in fluvial systems
description: A notebook to test a method for integrating microplastics within landscape evolution models
date: 2023-10-20
tags:
  - Shallow water equations
  - Sediment transport
thumbnail: public/thumbnail.png
---

### Notebooks on microplastic transport

These notebooks explore if we can include microplastic transport within a model that solves for the shallow water equations using the diffusive-wave approximation and an algorithm similar to the finite difference algorithm developed by [Bates et al. (2010)](https://doi.org/10.1016/j.jhydrol.2010.03.027). We assume microplastic transport can be approximated to be similar to a small sediment particle. We therefore apply the Meyer-Peter -- Muller empirical law by applying the hiding function of [Waldschläger
 and Schüttrumpf (2019)](https://pubs.acs.org/doi/full/10.1021/acs.est.9b05394), and assuming that the transport coefficeint is the same as that observed for sediments. The full model descripiton is in the notebook on the [desciption of the 1D model](./notebooks/microplastic-transport.ipynb). The aim of these notebooks and sensitivity tests (e.g. [Figure %s](#res-sensitivity)) is to explore under what numerical limits the system of equations hold.

```{figure} notebooks/sensitivity-resolution.png
:name: res-sensitivity
:align: center
:width: 80%

Example of the sensitivity of the 1D model to spatial resolution (number of cells), where plotted is the water flux out of the model domain and below the flux of microplastic particles, see the notebook [sensitivity - spatial resolution](./notebooks/sensitivity-resolution.ipynb). 
```

### Brief explanation of the transport law

For microplastic transport a modified Meyer-Peter -- Muller law is used. The flux of microplastic is modelled via the dimensionless Shields number,
```{math}
:label: shields
\theta = \frac{\tau_{b}}{\rho s g D_{i}}
```
where $\tau_{b}$ is the shear stress, $\rho$ is the water density, $s$ is the specific gravity of the plastic, 4g4 is acceleration due to gravity, and $D_{i}$ is the microplastic graoin size. The threshold Shields number for microplastic, above which the microplsatic will be in motion is given by the hiding function derived empitically by [(Waldschläger
 and Schüttrumpf, 2019)](https://pubs.acs.org/doi/full/10.1021/acs.est.9b05394) as,

$$ \theta_{tp} = 0.5588 \theta_t \left(\frac{D_{i}}{D_{m}}\right)^{-0.503} $$

where $\theta_t$ is the threshold stress for the median sediment grain size of the distribution in the active layer. Subsequently if the Shields number exceeds the threshold the dimensionless flux per unit width is,

$$ q^{\star} = F_{p} C_{p} \left(\theta - \theta_{tp}\right)^{1.5} $$

where $F_{p}$ is the fraction of microplastic in the active layer and $C_{p}$ is a coefficient normally dervied from rating curves, giving a flux of per unit width (in the 1D model units of m/sec) of,

$$ q_{p} = q^{\star}\left(sgD_{i}^3\right)^{1/2} $$

This can then be used as a law to calculate the quantity of material put into suspension and advected within the water column. The full integration of this into the transport of sediments is described in the [desciption of the 1D model notebook](./notebooks/microplastic-transport.ipynb).

### Brief description of the inpact of sediment layers

The 1D model uses the method described in [Van De Weil et al. (2007)](http://dx.doi.org/10.1016/j.geomorph.2006.10.024) to layer the sediment from a surface active layer to strata below. This allows for microplastic to be included only in a surface layer that can then be eroded and transported out of the model. This will allow for the accumulation of microplastic to be modelled as it is transported down the system. As the top active layer is eroded by the flow of water, the layers below get incroporated, with an update of the grain size distribution. This has the effect of modifying transport rates as successive layers are eroded into (e.g. microplastic flux in [Figure %s](#mp-flux); see the notebook [sensitivity - microplastic location and fall velocity](./notebooks/sensitivity-resolution.ipynb)). In this example the microplastic flux is returns to zero if hte fall velocity is slow as there is only a finite amount in the top active layer, in the strata below there is no microplastic. The step-like reduction in the flux is due to the erosion of strata layers at the outlet of the 1D model, that causes upward migrating changes in sediment flux due to the catchment-upward erosion into the layers. When the fall velocity is faster, in the modelled 24hr window, only a small fraction of the microplastic has reached the edge of the model domain. More on that in a future article.

```{figure} notebooks/sensitivity-mp-location.png
:name: mp-flux
:align: center
:width: 80%

Example of the the flux of microplastic when a small layer is placed in the middle of the model domain, where plotted is the water flux out of the model domain and below the flux of microplastic particles, see the notebook [sensitivity-mp-location](./notebooks/sensitivity-mp-location.ipynb).
```

For more explanation and to test the simple routines check out the notebooks for yourself.