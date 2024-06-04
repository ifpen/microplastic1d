#!/usr/bin/env python
# coding: utf-8

# # Test of senstivity of 1D model

# In[1]:

import pickle
import numpy as np
import matplotlib.pyplot as plt
import lib.solvers as mp


# parameters
g = 9.8  # gravity
rho_w = 1000  # water density
rho_p = 1300  # plastic density
s_p = rho_p/rho_w - 1
rho_s = 2600  # sediment density
s_s = rho_s/rho_w - 1
n_mannings = 0.03  # Mannings roughness
F = 0.8  # Froude number to limit water flux
Cp = 2.4  # transport law coefficient for plastic
Csuspmax = 0.4  # maximum proportion that can be suspended
active_layer = 1  # thickness of active layer
elim = 0.01  # water height above which there is erosion, transport, and deposition


# variables
precip = 0.01 / 3600  # constant single value m/sec

top_grain_proportions = np.array([[0.0001, 6.383e-01, 1.919e-01, 1.123e-01, 4.310e-02, 1.180e-02, 2.200e-03, 3.000e-04],
                                 [0.0001, 0.3244, 0.2335, 0.2303, 0.1375, 0.0508, 0.0187, 0.0047],
                                 [0.0001, 0.093,  0.1423, 0.2248, 0.2352, 0.1738, 0.0894, 0.0415]])
grain_proportions = np.array([[0, 6.383e-01, 1.919e-01, 1.123e-01, 4.310e-02, 1.180e-02, 2.200e-03, 3.000e-04],
                             [0, 0.3244, 0.2335, 0.2303, 0.1375, 0.0508, 0.0187, 0.0047],
                             [0, 0.093,  0.1423, 0.2248, 0.2352, 0.1738, 0.0894, 0.0415]])
grain_sizes = np.array([0.0003, 6.3e-6, 1.25e-4, 2.5e-4, 5e-4, 0.001, 0.002, 0.064])
drop_velocity = np.array([1e-3, 2.73e-3])


# numerical
tmax = 36000  # end time
xmin = 0
xmax = 5000
L = abs(xmax - xmin)
cfl = 0.01
n = 200
dx = L / n
hlim = 0


#slope
angle = 0.1

all_qs = []
all_qstot = []
all_qw = []
all_time = []

for cind in range(3):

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

    # RHS boundary
    RHSdh = 999
    
    for i in range(n):
        x[i] = i * dx
        z[i] = -np.tan(angle * np.pi / 180) * x[i];
        grains[i, :] = top_grain_proportions[cind, :] * active_layer
    
        for j in range(np.shape(strata)[1]):
            strata[i, j, :] = grain_proportions[cind, :] * active_layer

    z[x < 200] = z[x < 200] + 20  # create a topographic barrier
    z = z + np.max(np.abs(z)) + 1e-3
    zintial = z.copy()

    precipitation = precip * np.ones(n)
    precipitation[x < 200] = 0  # no precipitation on barrier.copy()
    
    t = 0
    itter = 0
    time = []
    
    while t < tmax:
    
        # calculate time step
        c = max(np.sqrt(g * h))
        if c > 0:
            dt = cfl * dx / c
        else:
            dt = tmax / 1000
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
        
        if itter % 1000 == 0:
            print(f'Time {t}, plastic erosion max = {np.max(h_eroded[:, 0])}, plastic deposit max = {np.max(h_deposit[:, 0])}')
        itter = itter + 1

    all_time.append(time)
    all_qs.append(qs)
    all_qstot.append(qstot)
    all_qw.append(qw)


all_file = f'output/sensitivity-hiding.pkl'
with open(all_file, 'wb') as picklefile:  
    pickle.dump([all_time, all_qw, all_qs, all_qstot], picklefile)

names = ['Silt rich', 'Sand rich', 'Gravel rich']
colors = ['b', 'k', 'r']

fig, axs = plt.subplots(2, figsize=[10, 6])
labels = ['Water flux (m$^2$/sec)',
          'MP flux (mm$^2$/sec)',]
for k in range(3):
    axs[0].plot(np.array(all_time[k]) / 3600, np.array(all_qw[k]) * 3600, color=colors[k])
    axs[1].plot(np.array(all_time[k]) / 3600, np.array(all_qs[k][1:, 0]) * 3600 * 1e6, color=colors[k])
axs[0].text(0, 28, '(a)', fontsize=12)
axs[0].set_xlim(0, np.array(all_time[k]).max() / 3600)
axs[0].set_ylabel(labels[0], fontsize=10)
axs[1].text(0, 14, '(b)', fontsize=12)
axs[1].set_xlim(0, np.array(all_time[k]).max() / 3600)
axs[1].set_ylabel(labels[1], fontsize=10)
axs[1].set_xlabel('Time (hr)', fontsize=10)
axs[1].legend(names)
plt.tight_layout()
plt.savefig('plots/sensitivity-hiding.png', dpi=300)
plt.show()
