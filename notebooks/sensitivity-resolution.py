#!/usr/bin/env python
# coding: utf-8

# # Senstivity - spatial resolution

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
import lib.solvers as mp


# ### Spatial resolution

# In[2]:


# parameters
g = 9.8  # gravity
rho_w = 1000  # water density
rho_p = 1300  # plastic density
s_p = rho_p/rho_w - 1
rho_s = 2600  # sediment density
s_s = rho_s/rho_w - 1
n_mannings = 0.03  # Mannings roughness
F = 0.99  # Froude number to limit water flux
Cp = 2.4  # transport law coefficient for plastic
Csuspmax = 0.4  # maximum proportion that can be suspended
active_layer = 1  # thickness of active layer
elim = 0.01  # water height above which there is erosion, transport, and deposition


# In[3]:


# variables
precip = 1e-2 / 3600  # constant single value m/sec

top_grain_proportions = np.array([0.0001, 0.3244, 0.2335, 0.2303, 0.1375, 0.0508, 0.0187, 0.0047])
grain_proportions = np.array([0.0000, 0.3244, 0.2335, 0.2303, 0.1375, 0.0508, 0.0187, 0.0047])
grain_sizes = np.array([0.0001, 6.3e-6, 1.25e-4, 2.5e-4, 5e-4, 0.001, 0.002, 0.064])
drop_velocity = np.array([1e-3, 2.73e-3])


# In[4]:


# RHS boundary
angle = 0.1  # gradient of initial condition
RHSangle = 0.1
RHSdh = 999  #-np.tan(RHSangle * np.pi / 180)


# In[5]:


# numerical
tmax = 3600 * 10  # end time
xmin = 0
xmax = 5000
L = abs(xmax - xmin)
cfl = 0.01

hlim = 0


# In[6]:


ns = [50, 200, 500]
colors = ['b', 'k', 'r']

all_qs = []
all_qstot = []
all_qw = []
all_time = []

fig, axs = plt.subplots(6, figsize=[12, 18])

for cind, n in enumerate(ns):

    dx = L / n

    # discretization of x, from 0 to n+1 => n+2 points (n interior points and 2 boundary points)
    x = np.zeros(n)  # x
    u = np.zeros(n)  # water velocity
    qL = np.zeros(n)  # water flux at left edge
    qR = np.zeros(n)  # water flux at right edge
    h = np.zeros(n)  # water height
    h_susp = np.zeros((n, len(drop_velocity)))  # suspended material height, microplastic and silt, 0 is microplastic
    z = np.zeros(n)  # topography
    grains = np.zeros((n, len(grain_sizes)))  # thickness of each grain size proportion, 0 is microplastic
    strata = np.zeros((n, 9, len(grain_sizes)))  # strata layers
   
    qw = []
    qstot = []
    qs = np.empty((1, len(grain_sizes)))

    # initial conditions
    #h = 1e-1 * np.ones(n)
    
    for i in range(n):
        x[i] = i * dx
        z[i] = -np.tan(angle * np.pi / 180) * x[i];
        grains[i, :] = top_grain_proportions * active_layer
    
        for j in range(np.shape(strata)[1]):
            strata[i, j, :] = grain_proportions * active_layer

    z[x < 200] = z[x < 200] + 20  # create a topographic barrier
    z = z + np.max(np.abs(z)) + 1e-3
    zintial = z.copy()

    precipitation = precip * np.ones(n)
    precipitation[x < 200] = 0  # no precipitation on barrier
    
    t = 0
    itter = 0
    time = []
    
    while t < tmax:
    
        # calculate time step
        c = max(np.sqrt(g * h))
        if c > 0:
            dt = cfl * dx / c
        else:
            dt = tmax/1000
        t = t + dt
        time.append(t)
            
        # calculate h and q (q = h*u)
        h, qL, qR, u = mp.water_flux_fd(h, z, qL, qR, u, precipitation, F, hlim, n_mannings, g, n, dt, dx, RHSdh) 
    
        # calculate erosion
        h_eroded, h_susp, z, grains = mp.erosion(h, h_susp, z, u, grains, grain_sizes, n_mannings, Cp, g, s_p, s_s, Csuspmax, n, dt, dx, elim)
             
        # calculate suspended sediment flux from current water flux (ignoring this time step's change in topo due to erosion)
        h_susp = mp.susp_transport(h, h_susp, u, n, dt, dx, elim)
        
        # calculate deposition
        h_deposit, z, grains = mp.deposition(h, h_susp, h_eroded, z, u, grains, drop_velocity, n, dt, dx, elim)
    
        # check and update active layer thickness
        grains, strata = mp.update_strata(grains, strata, active_layer, grain_proportions, n)
        
        # calculate flux that leaves
        qsn = np.zeros((1, len(grain_sizes)))
        for j in range(len(grain_sizes)):
            if j <= 1:  # suspended material
                qsn[0, j] = h_susp[-1, j] * u[-1]  # thickness in suspension * water velocity 
            else:
                qsn[0, j] = h_eroded[-1, j] * dx / dt  # quantity eroded * cell length / time step duration
        qs = np.append(qs, qsn, axis=0)
        qstot.append(np.sum(qsn))
        qw.append(qL[-1])
        
        if itter % 10000 == 0:
            print(f'Time {t}, plastic erosion max = {np.max(h_eroded[:, 0])}, plastic deposit max = {np.max(h_deposit[:, 0])}')
        itter = itter + 1

    all_time.append(time)
    all_qs.append(qs)
    all_qstot.append(qstot)
    all_qw.append(qw)

    axs[0].plot(x, h, color=colors[cind])
    axs[0].set_ylabel('Water depth (m)')
    axs[1].plot(x, u, color=colors[cind])
    axs[1].set_ylabel('Water velocity (m/sec)')
    axs[2].plot(x, h_susp[:, 0], color=colors[cind])
    axs[2].set_ylabel('Depth of suspended plastic (m)')
    axs[3].plot(x, h_eroded[:, 0], color=colors[cind])
    axs[3].set_ylabel('Plastic depth eroded (m)')
    axs[4].plot(x, z - zintial, color=colors[cind])
    axs[4].set_ylabel('Elevation difference (m)')
    axs[5].plot(x, grains[:, 0] / np.sum(grains, axis=1), color=colors[cind])
    axs[5].set_ylabel('Proportion plastic in active layer')
    axs[5].set_xlabel('Distance (m)')

names = []
for n in ns:
    names.append(f'res: {n}')
axs[5].legend(names)
plt.show()


# In[7]:


fig, axs = plt.subplots(10, figsize=[12, 18])
labels = ['qw(m$^2$/hr)',
          'qs (m$^2$/hr)',
          'plastic (m$^2$/hr)',
          'silt (m$^2$/hr)',
          'very fine sand (m$^2$/hr)',
          'fine sand (m$^2$/hr)',
          'medium sand (m$^2$/hr)',
          'coarse sand (m$^2$/hr)',
          'granule (m$^2$/hr)',
          'pebble (m$^2$/hr)']
for k in range(len(ns)):
    axs[0].plot(np.array(all_time[k]) / 3600, np.array(all_qw[k]) * 3600, color=colors[k])
    axs[1].plot(np.array(all_time[k]) / 3600, np.array(all_qstot[k]) * 3600, color=colors[k])
axs[0].set_ylabel(labels[0])
axs[1].set_ylabel(labels[1])
for i in range(8):
    for k in range(len(ns)):
        axs[i + 2].plot(np.array(all_time[k]) / 3600, np.array(all_qs[k][1:, i]) * 3600, color=colors[k])
    axs[i + 2].set_ylabel(labels[i + 2])
axs[i + 2].set_xlabel('time (hr)')
names = []
for n in ns:
    names.append(f'res {n}')
axs[i + 2].legend(names)
plt.show()


# In[11]:


fig, axs = plt.subplots(2, figsize=[10, 6])
labels = ['Water flux (m$^2$/hr)',
          'MP flux (mm$^2$/hr)',]
for k in range(len(ns)):
    axs[0].plot(np.array(all_time[k]) / 3600, np.array(all_qw[k]) * 3600, color=colors[k])
    axs[1].plot(np.array(all_time[k]) / 3600, np.array(all_qs[k][1:, 0]) * 3600 * 1e6, color=colors[k])
#axs[0].plot([0, np.array(all_time[k]).max() / 3600], [qss, qss], 'k--')
axs[0].text(0, 52, '(a)', fontsize=12)
axs[0].set_xlim(0, np.array(all_time[k]).max() / 3600)
axs[0].set_ylabel(labels[0], fontsize=10)
axs[1].text(0, 4.1, '(b)', fontsize=12)
axs[1].set_xlim(0, np.array(all_time[k]).max() / 3600)
axs[1].set_ylabel(labels[1], fontsize=10)
axs[1].set_xlabel('Time (hr)', fontsize=10)
names = []
for n in ns:
    names.append(f'res {n}')
axs[1].legend(names)
plt.tight_layout()
plt.savefig('sensitivity-resolution.png', dpi=300)
plt.show()


# In[9]:


np.array(all_qw[k][-1]) * 3600


# In[10]:


dzh = (z[-2] + h[-2] - z[-1] - h[-1]) / dx
qss = np.power(h[-1], 5/3) / n_mannings * np.power(dzh, .5) * 3600
qss


# In[ ]:




