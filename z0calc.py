#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Mar  8 14:14:54 2024

@author: u1474964
Thomas Wright
z0 Calc
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as md
import datetime
from importIPAQS30 import * #NOQA
import pickle

# Importing data and getting applicable fields
dfarr = importIPAQS30()     #NOQA
velVec = getVelVec()        #NOQA
allustar = getAllUstar()    #NOQA
times = getTimes()          #NOQA
velMag = getVelMag()        #NOQA
MO = getMO()                #NOQA
heatFlux = getHeatFlux()    #NOQA

z = 2. # m
K = 0.41
z0_avg = []
MO_test = []
z0_all = np.full((len(times),16), np.nan)

# Creating initial guesses for variables, seem to be arbitrary, could change to zero
median_stored, median = .005, .005
mean_stored, mean = .005, .005
std_stored, std = .005, .005

# Iterate to find proper std and mean
for run in range(2):
    
    # Calculate statistics (only matters for second run)
    if run==1:
        print("2nd run, processing data")
        
        median_stored = np.nanmedian(z0_all)
        mean_stored = np.nanmean(z0_all)
        std_stored = np.nanstd(z0_all)
    
    # Reset z0 array
    z0_all = np.full((len(times),16), np.nan)
        
    # Loop through all times and sites
    for tstep in range(len(times)):
        for site in range(16):
            
            # Neutrally Stratified
            if abs(z/MO[tstep][site])< 0.01:  
                # Calculate for neutral
                z0_all[tstep,site] = z/(np.exp(velMag[tstep][site]*K/allustar[tstep][site]))
            
            # Stable conditions
            elif z/MO[tstep][site] > 0.01:
                # Calculate for stable
                z0_all[tstep,site] = z/(np.exp(velMag[tstep][site]*K/allustar[tstep][site] - 4.7*z/MO[tstep][site]))
            
            # Unstable conditions
            elif z/MO[tstep][site] < -0.01:
                # Calculate for unstable
                x = (1 - 15*z/MO[tstep][site])**(1/4)
                
                z0_all[tstep,site] = z/(np.exp(velMag[tstep][site]*K/allustar[tstep][site] - 
                                        (-2*np.log((1+x)/2) - np.log((1 + x**2)/2) + 
                                         2*np.arctan(x) - np.pi/2)))
    
            
            # If second run, replace outliers
            if run==1:
                if z0_all[tstep,site] > 2*std_stored + mean:
                    z0_all[tstep,site] = median
            
            # If value is less than machine precision
            # !FIX! Maybe do this as a nan? Maybe not necessary but want to make this create nans instead of infinite vals
            if z0_all[tstep,site] < np.finfo(np.float64).eps:
                z0_all[tstep,site] = np.nan

# For plotting
times_datetime = [datetime.strptime(ts, '%Y-%m-%d %H:%M:%S') for ts in times]

plt.figure(dpi=300)
for i in range(z0_all.shape[1]):
    plt.scatter(times_datetime, z0_all[:,i], s=2,color=str(i/18))
plt.xlabel("Time [LST]",fontsize=16)
plt.ylabel(r"$z_0$ [m]",fontsize=16)
plt.gca().xaxis.set_major_locator(plt.MaxNLocator(16))
plt.xticks(rotation=45)
plt.gca().xaxis.set_major_formatter(md.DateFormatter('%d-%m'))
plt.ylim(0,1.4)
plt.xlim(times_datetime[0],times_datetime[-1])
plt.grid()

plt.savefig("/home/user/Downloads/z0.png")
plt.show()

print("Average z0 is %.10f [m] or %.2f [mm]" % (np.nanmean(z0_all),np.nanmean(z0_all)*1000))

#%% Save File

#with open("z02.pkl", "wb") as fp:
#    pickle.dump(z0_all, fp)
    
print("Saved")

#%% Test Plotting
'''
plt.figure(dpi=100)
plt.plot(times_datetime[48:96], np.full_like(MO[48:96],2.)/MO[48:96])
plt.ylabel(r"z/L [-]")
plt.xlabel("Local Time (MDT)")
plt.title("July 2nd Monin-Obukhov Length")
#plt.gca().xaxis.set_major_locator(plt.MaxNLocator(15))
plt.xticks(rotation=45)
plt.gca().xaxis.set_major_formatter(md.DateFormatter('%m-%d %H:%M'))
plt.show()
'''
