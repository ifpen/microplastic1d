#!/usr/bin/env python
# coding: utf-8

# # Description of 1D model

# In[1]:


import sys
import numpy as np
import matplotlib.pyplot as plt


# ## Solution to St. Venant
# 
# $$ \frac{\partial h}{\partial t} + \frac{\partial}{\partial x}\left(hu\right) = p $$
# 
# $$ \frac{\partial}{\partial t}\left(hu\right) + \frac{\partial}{\partial x}\left(\alpha_0 hu^{2} + \alpha_1 g\frac{h^{2}}{2}\right) = -gh\frac{\partial z}{\partial x} - \tau $$
# 
# Where $h$ is the water depth, $u$ is the velocity, $p$ is the precipitation rate, $g$ is gravity, and $\tau$ is the fraction term. I will use the same friction model as Lisflood-FP ([Bates et al. 2010](https://doi.org/10.1016/j.jhydrol.2010.03.027)),
# 
# $$ \tau = g\frac{n^{2} (hu)^{2}}{h^{7/3}} $$
# 
# where $n$ is Manning's roughness, $\alpha_0\in \{0,1\}$ and $\alpha_1\in \{0,1\}$. 
# 
# To begin with I'll keep the finite difference approach and make the diffusive-wave assumption, or $\alpha_0 = 0$ and $\alpha_0 = 1$,
# 
# $$ \frac{\partial}{\partial t}\left(hu\right) + \frac{\partial}{\partial x}\left(g\frac{h^{2}}{2}\right) = -gh\frac{\partial z}{\partial x} - \tau $$

# ## First try numerical scheme
# 
# I will re-write the momentum balance as,
# 
# $$ \frac{\partial q}{\partial t}  = - gh\frac{\partial \left(h + z\right)}{\partial x} - \frac{gn^{2} (q)^{2}}{h^{7/3}} $$
# 
# where $q = hu$. I will try to solve the equations using as simple as I can finite difference method, as I don't yet understand how to add a source term into the well-balanced finite volume solutions. Let $\Delta t$ be the time step, then
# 
# $$ q_{t+\Delta t} - q_{t} = -\Delta t g h_{t} dh_{t} - \frac{\Delta t gn^{2} q_{t + \Delta t}^{2}}{h_{t}^{7/3}} $$
# 
# where $ dh_{t} \approx \frac{\partial h + z}{\partial x} $. This can be re-arranged to give,
# 
# $$ \frac{\Delta t gn^{2}}{h_{t}^{7/3}} q_{t + \Delta t}^{2} + q_{t + \Delta t} - \left[q_{t} - \Delta t g h_{t} dh_{t}\right] = 0 $$
# 
# which I can write as,
# 
# $$ \alpha q_{t + \Delta t}^{2} + q_{t + \Delta t} - q_{0} = 0$$
# 
# This has a solution with a real and imaginary part,
# 
# $$ q_{t + \Delta t} = \frac{-1 \pm \sqrt{1 + 4\alpha q_{0}}}{2\alpha} $$
# 
# which I can write as,
# 
# $$ \alpha q_{t + \Delta t} = \frac{1}{2} \left(-1 \pm \sqrt{1 + 4\alpha q_{0}} \right) $$
# 
# Therefore, returning to the solution above, the numerical scheme is,
# 
# $$ q_{t + \Delta t} = \frac{q_{0}}{1 + \alpha q_{t + \Delta t}} $$
# 
# where the $\alpha q_{t + \Delta t}$ on the RHS is estimated from the quadratic solution above.
# 
# I will solve the flux at the cell edges, and the water height at the cell centres. To do this I will need to approximate the hydraulic gradient, $dh$, and water height $h$, at the cell edges. The water height at the cell edges is not a trivial problem, and I will use an approach similar to that of [Adusse et al., 2004](https://doi.org/10.1051/m2an/2010036) for the height, as used in Caesar-Lisflood [(Coulthard et al., 2013)](https://doi.org/10.1002/esp.3478):
# 
# $$ h_{L} = max\left(z_{i} + h_{i}, z_{i-1} + h_{i-1}\right) - max\left(z_{i-1}, z_{i}\right) $$
# $$ h_{R} = max\left(z_{i} + h_{i}, z_{i+1} + h_{i+1}\right) - max\left(z_{i+1}, z_{i}\right) $$
# 
# For the gradient I have,
# 
# $$ dh_{L} = \frac{\left(h_{i} + z_{i}\right) - \left(h_{i-1} + z_{i-1}\right)}{\Delta x} $$
# $$ dh_{R} = \frac{\left(h_{i+1} + z_{i+1}\right) - \left(h_{i} + z_{i}\right)}{\Delta x} $$
# 
# Therefore I am assuming a linear interpolation between cells to estimate the height at the edges.

# ### Boundary conditions
# 
# On the LHS I will take the hydraulic gradient as 0. On the RHS I will fix the hydraulic gradient. I will assume that the water depth at the edge can be approximated by the depth in the cell.
# 
# LHS:
# 
# $$ h_{LHS} = h_{0} $$
# $$ dh_{LHS} = 0 $$
# 
# RHS:
# 
# I fix the slope to be equal to the hydraulic slope on the left side of the last cell $N$, $dh_{L, N}$,
# $$ dh_{RHS} = dh_{L, N} $$
# I assume that the topographic slope is constant at the outlet, and define a *ghost cell*, $N+1$, outside the boundary to be able to calculate the water height using,
# $$ h_{R} = max\left(z_{N} + h_{N}, z_{N+1} + h_{N+1}\right) - max\left(z_{N+1}, z_{N}\right) $$
# where,
# $$ z_{N+1} = 2z_{N} - z_{N-1} $$
# and
# $$ h_{N+1} = 2h_{N} - h_{N-1} $$
# 

# In[2]:


def water_flux_fd(h, z, qL, qR, u, precipitation, F, hlim, n_mannings, n, dt, dx):

    g = 9.81 
    
    hn = np.zeros(n)
    qnL = np.zeros(n)
    qnR = np.zeros(n)
    
    # calculate h and q (q = h*u)
    for i in range(n):

        # add precipitation first

        h[i] = h[i] + precipitation[i] * dt
        
        # calculate outflux q[i] only if the flow height exceeds the flow limit
        if h[i] > hlim:
            
            # left and right gradient including topo
            if i > 0 and i < n - 1:
                hL = np.max([np.max([z[i] + h[i], z[i-1] + h[i-1]]) - np.max([z[i-1], z[i]]), 0])
                hR = np.max([np.max([z[i] + h[i], z[i+1] + h[i+1]]) - np.max([z[i+1], z[i]]), 0])
                dhL = ((z[i] + h[i]) - (z[i-1] + h[i-1])) / dx
                dhR = ((z[i+1] + h[i+1]) - (z[i] + h[i])) / dx

            elif i == 0:  # LHS boundary
                hL = h[i]  #hlim
                hR = np.max([np.max([z[i] + h[i], z[i+1] + h[i+1]]) - np.max([z[i+1], z[i]]), 0])
                dhL = 0
                dhR = ((z[i+1] + h[i+1]) - (z[i] + h[i])) / dx        
                
            else:  # RHS boundary
                hL = np.max([np.max([z[i] + h[i], z[i-1] + h[i-1]]) - np.max([z[i-1], z[i]]), 0])
                dhL = ((z[i] + h[i]) - (z[i-1] + h[i-1])) / dx
                dhR = dhL
                hR = np.max([np.max([z[i] + h[i], 2 * z[i] - z[i-1] + 2 * h[i] - h[i-1]]) - np.max([z[i], 2 * z[i] - z[i-1]]), 0])  #h[i] + h[i] - h[i-1]
                       
            q0L =   qL[i] - g * hL * dt * dhL
            q0R =   qR[i] - g * hR * dt * dhR
            
            # solution of quadratic equation
            if hL > 0:
                alphaL = dt * g * n_mannings * n_mannings  / np.power(hL, 7.0/3)
                alpha_qL = 0.5 * (np.sqrt(1 + 4 * alphaL * abs(q0L)) - 1)
                qnL[i] = q0L / (1 + alpha_qL)
            else:
                qnL[i] = qL[i]

            if hR > 0:
                alphaR = dt * g * n_mannings * n_mannings  / np.power(hR, 7.0/3)
                alpha_qR = 0.5 * (np.sqrt(1 + 4 * alphaR * abs(q0R)) - 1)
                qnR[i] = q0R / (1 + alpha_qR)
            else:
                qnR[i] = qR[i]
        
            # flux limiter
            if hL > 0:
                if qnL[i]/(hL * np.sqrt(g * hL)) > F:
                    # print(f'flux limited left [{i}]')
                    qnL[i] = F * hL * np.sqrt(g * hL)
            if hR > 0:
                if qnR[i]/(hR * np.sqrt(g * hR)) > F:
                    # print(f'flux limited right [{i}]')
                    qnR[i] = F * hR * np.sqrt(g * hR)
            
        else :
            qnL[i] = 0
            qnR[i] = 0
            
        # new water height
        hn[i] = h[i] - dt * (qnR[i] - qnL[i]) / dx
        
        if hn[i] < 0:
            hn[i] = 0
    
        # update 
        qL[i] = qnL[i]
        qR[i] = qnR[i]
        h[i] = hn[i]
        if h[i] > 0:
            u[i] = 0.5 * (qnL[i] + qnR[i]) / hn[i]  # take mean flux for water velocity
    
    return h, qL, qR, u


# ## Parameters

# In[3]:


# parameters
g = 9.81
n_mannings = 0.03  # Mannings roughness
F = 999  # Froude number to limit water flux
angle = 0.1  # gradient of initial condition


# In[4]:


# variables
precip = 1e-2 / 3600  # constant single value m/sec


# In[5]:


# numerical
tmax = 36000  # end time
n = 200
xmin = 0
xmax = 5000
L = abs(xmax - xmin)
dx = L / n
cfl = 0.01
hlim = 0


# In[6]:


# discretization of x, from 0 to n+1 => n+2 points (n interior points and 2 boundary points)
x = np.zeros(n)  # x
u = np.zeros(n)  # water velocity
qL = np.zeros(n)  # water flux at left edge
qR = np.zeros(n)  # water flux at right edge
h = np.zeros(n)  # water height
z = np.zeros(n)  # topography

qw = []
qstot = []


# In[7]:


# initial conditions
#h = 1 * np.ones(n)

precipitation = precip * np.ones(n)
precipitation[0:10] = 0

for i in range(n):
    x[i] = i * dx
    z[i] = -np.tan(angle * np.pi / 180) * x[i];

z[0:9] = z[0:9] + 20
z = z + np.max(np.abs(z)) + 1e-3

zintial = z.copy()


# ### Initial condition
# 
# The model will be set up with an initial condition of a constant slope of 5° with an elevation of 0 m at the outlet on the RHS. The water depth, $h$, is intitally 0.1 m and the rainfall rate is 1 m/hr.

# In[8]:


fig, axs = plt.subplots(2, figsize=[6, 5])
axs[0].plot(x, z, 'k')
axs[0].text(0, 1.1 * z.max(), '(a)', fontsize=12)
axs[0].set_ylabel('Elevation (m)', fontsize=10)
axs[0].set_xlim(x.min(), x.max())
axs[1].plot(x, precipitation * 3600, 'k')
axs[1].text(0, 1.1 * (precipitation * 3600).max(), '(b)', fontsize=12)
axs[1].set_ylabel('Precipitation rate (m/sec)', fontsize=10)
axs[1].set_xlabel('Distance (m)', fontsize=10)
axs[1].set_xlim(x.min(), x.max())
plt.tight_layout()
plt.savefig('plots/initial_condition.png', dpi=300)
plt.show()


# In[9]:


t = 0
itter = 0
time = []

while t < tmax:

    # calculate time step
    c = max(np.sqrt(g * h))
    if c > 0:
        dt = cfl * dx / c
    else:
        dt = tmax / 10000
    t = t + dt
    time.append(t)

    # calculate h and q (q = h*u)
    h_ = h
    h, qL, qR, u = water_flux_fd(h, z, qL, qR, u, precipitation, F, hlim, n_mannings, n, dt, dx) 
        
    qw.append(qR[-1])
    
    itter = itter + 1


# In[10]:


fig, axs = plt.subplots(1, figsize=[8, 4])
axs.plot(x, h)
axs.set_ylabel('Water depth (m)')
plt.tight_layout()
plt.show()


# ## Steady state
# 
# ### Mass balance
# 
# $$ \frac{\partial h}{\partial t} + \frac{\partial}{\partial x}\left(hu\right) = p $$
# 
# With $hu = q$ and at steady state the time differential is zero,
# 
# $$ \frac{\partial}{\partial x}\left(hu\right) = p $$
# 
# $$ \int_{q_{x=0}}^{q_{x=L}} dq = \int_{0}^{L} p dx $$
# 
# and therefore,
# 
# $$q_{x=L} - q_{x=0} = pL $$
# 
# For the values of precipitation used, that there is no flow out from the left hand side, and given that the length of effective rainfall is 4800 m, then the steady state water flux should be 48 m<sup>2</sup>/hr.
# 
# ### Momentum balance
# 
# $$ \frac{\partial q}{\partial t}  = - gh\frac{\partial (h + z)}{\partial x} - \frac{gn^{2} (q)^{2}}{h^{7/3}} $$
# 
# At steady state, $\partial q/ \partial t = 0$, therefore by re-arranging the above equation I can write,
# 
# $$ q_{x=L} = \frac{h^{5/3}}{n}\frac{\partial(h+z)}{\partial x}|_{x=L} $$
# 
# 
# 

# In[11]:


# mass balance steady state
xp = x[h > 0]
qss_mas = precipitation.max() * (xp[-1] - xp[0]) * 3600

dzh = (z[-2] + h[-2] - z[-1] - h[-1]) / dx
qss_mom = np.power(h[-1], 5/3) / n_mannings * np.power(dzh, .5) * 3600


# In[12]:


fig, axs = plt.subplots(1, figsize=[8, 4])
labels = ['water (m$^2$/sec)']
axs.plot(np.array(time) / 3600, np.array(qw) * 3600)
axs.plot([0, 10], [qss_mas, qss_mas], 'k--')
axs.plot([0, 10], [qss_mom, qss_mom], 'r--')
axs.set_ylabel(labels[0])
axs.set_xlabel('time (hr)')
plt.legend(['Model', 'Steady State from mass eq.', 'Steady State from momentum eq.'])
plt.tight_layout()
plt.show()


# In[ ]:




