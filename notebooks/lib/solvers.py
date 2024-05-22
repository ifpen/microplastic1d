"""
Functions to solve St. Venant-like equations, microplastic and sediment transport down a slope
"""

import sys
import numpy as np

def water_flux_fd(h, z, qL, qR, u, precipitation, F, hlim, n_mannings, g, n, dt, dx, RHS_hydraulic_gradient):
    """
    Function to solve St. V. with diffusive approx. with finite differences, implicit
    :param h: water depth
    :param z: topography
    :param qL: water flux on left edge
    :param qR: water flux on right edge
    :param u: water velocity 
    :param precipitation: precipitation rate
    :param F: maximum Froude number (flux limiter)
    :param hlim: minimum water depht above which St. V. is solved
    :param n_mannings: Manning's number
    :param g: gravity
    :param n: model domain size
    :param dt: time step size
    :param dx: cell length
    :param RHS_hydraulic_gradient: hydraulic gradient out of the model on the RHS
    :return h: water depth
    :return qL: water flux on left edge
    :return qR: water flux on right edge
    :return u: water velocity 
    """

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
                if RHS_hydraulic_gradient <= 0:
                    dhR = RHS_hydraulic_gradient
                else:
                    dhR = dhL
                hR = np.max([np.max([z[i] + h[i], 2 * z[i] - z[i-1] + 2 * h[i] - h[i-1]]) - np.max([z[i], 2 * z[i] - z[i-1]]), 0])  #h[i] + h[i] - h[i-1]
            
            #    print(f'hR = {hR} and dhR = {dhR}')
            #if i == n - 2:
            #    print(f'hRn = {hR} and dhRn = {dhR}')
            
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


def tau_b_(h, u, mannings):
    """
    Shear stress
    :param h: water depth
    :param u: water velocity
    :param mannings: Manning's number
    :return tau_b: shear stress
    """
    rho_w = 1000
    Cf = mannings * mannings * np.power(h, -0.333333)
    return rho_w * Cf * u * u


def ustar_(h, u, mannings):
    """
    Shear velocity
    :param h: water depth
    :param u: water velocity
    :param mannings: Manning's number
    :return ustar: shear velocity
    """
    gsqrt = 3.1305
    return mannings * u * gsqrt * np.power(h, -0.166667)


def tau_ri_(Di, Dm, Fs, rho_s):
    """
    Reference shear stress
    :param Di: grain size
    :param Dm: median grain size
    :param Fs: sand fraction
    :param rho_s: Sediment density
    :return tau_ri: reference shear stress
    """
    g = 9.8
    return (0.021 + (0.015 * np.exp(-20 * Fs))) * (rho_s * g * Dm) * np.power((Di / Dm), (0.67 / (1 + np.exp(1.5 - (Di / Dm)))))


def Fsand_(grains):
    """
    Ratio of sand grains to the rest
    :param grains: grain distribution at given location in active layer
    :return Fs: sand fraction
    """
    return np.sum(grains[1:3]) / np.sum(grains)


def Dmedian(grains, dsize):
    """
    Median grain size in the active layer
    :param grains: grain distribution at given location in active layer
    :param dsize: grain sizes
    :return D50: median grain size
    """
    Ftot = np.sum(grains)
    cumtot = np.cumsum(grains)
    
    i = 2
    while (cumtot[i] < 0.5 * Ftot and i < 8):
        i = i + 1
    
    if (i == 2):
        mind = np.log(dsize[i])
        maxd = np.log(dsize[i])
    else:
        mind = np.log(dsize[i-1])
        maxd = np.log(dsize[i])
    
    D50 = np.exp(maxd - ((maxd - mind) * ((cumtot[i] - (Ftot * 0.5)) / (cumtot[i] - cumtot[i - 1]))))
    
    if (Ftot < 1e-7):
        D50 = 0
    
    return D50


def threshold_Shields_(Dp, Dm):
    """
    Microplastic Sheilds threshold
    :param Dp: microplastic grain size
    :param Dm: median grain size of active layer
    :return theta_t: threshold Shields number
    """
    sediment_threshold_Shields = 0.0495
    return 0.5588 * sediment_threshold_Shields * np.power(Dp / Dm, -0.503)


def erosion(h, h_susp, z, u, grains, grain_sizes, n_mannings, Cp, g, s_p, s_s, Csuspmax, n, dt, dx, elim):
    """
    Erosion of the active layer to calculate sediment loss for each grain size
    :param h: water depth
    :param h_susp: thickness of suspended material in water column
    :param z: topography
    :param u: water velocity
    :param grains: grain distribution in active layer
    :param grain_sizes: grain sizes
    :param n_mannings: Manning's number
    :param Cp: microplasitc transport coefficient
    :param g: gravity
    :param s_p: specific gravity for microplastic
    :param s_s: specific gravity for sediment
    :param Csuspmax: maximum transport capacity of water column
    :param n: model domain size
    :param dt: time step size
    :param dx: cell length
    :param elim: minimum water depth for erosion, transport and depostion
    :return h_eroded: thickness eroded
    :return h_susp: thickness of suspended material in water column
    :return z: topography
    :return grains: grain distribution in active layer
    """
    
    rho_w = 1000
    rho_s = rho_w * (s_s + 1)

    h_eroded = np.zeros((n, len(grain_sizes)))  # change in elevation for erosion for each grain size
    Fs = Fsand_(grains)  # Sand fraction for Wilcock & Crowe
    
    for i in range(n):
        if h[i] > elim:
            tau = tau_b_(h[i], u[i], n_mannings)  # shear stress
            ustar = ustar_(h[i], u[i], n_mannings)  # shear velocity
            Dm = Dmedian(grains[i][:], grain_sizes)  # median grain size in active layer
            Ftot = np.sum(grains[i][:])  # sum of grain size thickness
            
            for j in range(len(grain_sizes)):
                Di = grain_sizes[j]           
                
                if j == 0:  # microplastic
                    theta = tau / (rho_w * s_p * g * Di)
                    theta_tp = threshold_Shields_(Di, Dm)
                    if theta - theta_tp > 0:
                        Fp = grains[i][j] / Ftot
                        qstar = Fp * Cp * np.power(theta - theta_tp, 1.5)
                        h_eroded[i, j] = dt * qstar * np.sqrt(s_p * g * Di * Di * Di)  # / dx
                    
                else:  # sediment
                    Fi = grains[i][j] / Ftot
                    tau_ri = tau_ri_(Di, Dm, Fs, rho_s)
                    if tau / tau_ri < 1.35:
                        Wi_star = 0.002 * np.power(tau / tau_ri, 7.5)
                    else:
                        Wi_star = 14 * np.power(1 - (0.894 / np.power(tau / tau_ri, 0.5)), 4.5)
                    h_eroded[i, j] = dt * Fi * ustar * ustar * ustar * Wi_star  / (s_s * g)  # * dx)
    
                if h_eroded[i, j] > grains[i, j]:  # cant erode more than is available
                    h_eroded[i, j] = grains[i, j]
    
                if j <= 1:  # suspended material transport capacity
                    if (h_eroded[i, j] + h_susp[i, j]) / h[i] > Csuspmax :  # keep below transport capacity
                        h_eroded[i, j] = h[i] * Csuspmax - h_susp[i, j]
                    if h_eroded[i, j] < 0:  # check if subtraction goes negative
                        h_eroded[i, j] = 0
                    h_susp[i, j] = h_susp[i, j] + h_eroded[i, j]  # update suspended load with that eroded
    
                else:
                    if h_eroded[i, j] < 0:  # just to be sure
                        h_eroded[i, j] = 0
            
                # update grain size thickness and elevation
                grains[i, j] = grains[i, j] - h_eroded[i, j]          
                z[i] = z[i] - h_eroded[i, j]
    
    return h_eroded, h_susp, z, grains


def susp_transport(h, h_susp, u, n, dt, dx, elim):
    """
    Transport of suspended material
    :param h: water depth
    :param h_susp: thickness of suspended material in water column
    :param u: water velocity
    :param n: model domain size
    :param dt: time step size
    :param dx: cell length
    :param elim: minimum water depth for erosion, transport and depostion
    :return h_susp: thickness of suspended material in water column
    """
    for j in range(np.shape(h_susp)[1]):      
        for i in range(n):  # calculate the change in suspended load thickness
            
            if h[i] > elim:
                
                if u[i] < 0:  # shift if there is a negative flow (should never happen?)
                     print(f'negative velocity at cell {i}, u[{i}] = {u[i]}')
                     sys.exit(1)
                else:
                    h_susp[i, j] = h_susp[i, j] + (u[i-1] * h_susp[i - 1, j] - u[i] * h_susp[i, j]) * dt / dx

    return h_susp


def deposition(h, h_susp, h_eroded, z, u, grains, drop_velocity, n, dt, dx, elim):
    """
    Thickness deposited
    :param h: water depth
    :param h_susp: thickness of suspended material in water column
    :param h_eroded: thickness eroded
    :param z: topography
    :param u: water velocity
    :param grains: grain distribution in active layer
    :param drop_velocity: settling velocity of grains in suspension
    :param n: model domain size
    :param dt: time step size
    :param dx: cell length
    :param elim: minimum water depth for erosion, transport and depostion
    :return h_deposit: thickness deposited
    :return z: topography
    :return grains: grain distribution in active layer
    """
    
    h_deposit = np.zeros((n, len(drop_velocity)))  # change in elevation for deposition for suspended material
    
    for i in range(n):
         for j in range(np.shape(grains)[1]):
             if h[i] > elim:
                 if j <= 1:  # suspended material
                     h_deposit[i, j] = dt * drop_velocity[j] * h_susp[i, j] / h[i]
                     if h_deposit[i, j] > h_susp[i, j]:
                         h_deposit[i, j] = h_susp[i, j]
    
                     #if i == n - 1:  # RHS boundary no deposition -> fixed elevation
                     #    h_deposit[i, j] = 0
    
                     # update    
                     h_susp[i, j] = h_susp[i, j] - h_deposit[i, j]
                     grains[i, j] = grains[i, j] + h_deposit[i, j]
                     z[i] = z[i] + h_deposit[i, j]
            
                 else:  # bed load just shifts to the next cell
                     if u[i] > 0:  # shift if there is a positive flow
                         if i > 0:  # do nothing for LHS
                             grains[i, j] = grains[i , j] + (u[i-1] * h_eroded[i - 1, j] - u[i] * h_eroded[i, j]) * dt / dx
                             z[i] = z[i] + (u[i-1] * h_eroded[i - 1, j] - u[i] * h_eroded[i, j]) * dt / dx
                         else:
                             z[i] = z[i] - u[i] * h_eroded[i, j] * dt / dx
                     if u[i] < 0:  # shift if there is a negative flow (should never happen?)
                         print(f'negative velocity at cell {i}, u[{i}] = {u[i]}')
                         sys.exit(1)

    return h_deposit, z, grains


def update_strata(grains, strata, active_layer, grain_proportions, n):
    """
    From Caesar code, update of strata after too much erosion or deposition
    :param grains: grain distribution in active layer
    :param strata: strata layers
    :param active_layer: thickness of ideal active layer
    :param grain_proportions: initial grain size proportions
    :param n: model domain size
    :return grains: grain distribution in active layer
    :return strata: strata layers
    """
    for i in range(n):
        Ftot = np.sum(grains[i, :])  # sum of grain size thickness
        if Ftot < 0.25 * active_layer :  # add the current active layer to the layer below and create a new bottom layer
            print(f'active layer is too thin at cell [{i}]')
            for j in range(len(grain_proportions)):
                grains[i, j] = grains[i, j] + strata[i, 0, j]
            for z in range(np.shape(strata)[1]-1):
                strata[i, z, :] = strata[i, z+1, :]
            strata[i, z+1, :] = grain_proportions * active_layer
            
        if Ftot > 1.5 * active_layer :  # create a new top strata layer and remove the bottom layer
            print(f'active layer is too thick at cell [{i}]')
            for z in range(np.shape(strata)[1]-1, 1, -1):
                strata[i, z, :] = strata[i, z-1, :]
            for j in range(len(grain_proportions)):
                new_strata = active_layer * grains[i, j] / Ftot
                strata[i, 0, j] = new_strata
                grains[i, j] = grains[i, j] - new_strata
    return grains, strata