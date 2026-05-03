# -*- coding: utf-8 -*-
"""
Created on Thu Nov 29 14:14:59 2018

@author: Apu
"""
import numpy as np
import matplotlib.pyplot as plt
from pylibs import sts_matplotlib

def dump_cal_visualise(G,H,run_mode,cal_name_preamble,cdump_R,cdump_I,cal_mat_correction):

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    ###########################################
    # Cal Dump Format for C code
    ###########################################
    
    cdump_R= +G.real
    cdump_I= -G.imag # conjugation 
    
    np.savetxt(cal_name_preamble+'_cdump_R.txt',cdump_R,delimiter=',',fmt='%14.8f')
    np.savetxt(cal_name_preamble+'_cdump_I.txt',cdump_I,delimiter=',',fmt='%14.8f')
    
    ###########################################
    # Plotting
    ###########################################
    
    plt.figure(3)
    for i in range(4): # RX loop
        plt.subplot(1,4,i+1)
        plt.title('RX phase delta vs TX')
        for j in range(4): # TX loop
            z= H[j,i]/H[j,0]    
            plt.plot(z.real,z.imag,c=colx[j],marker=symx[j],ms=10)
            print(i,j,np.rad2deg(np.angle(z)))
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
        plt.axis('equal')
        plt.axis([-1.2,1.2,-1.2,1.2]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid(True)
    
    plt.savefig(cal_name_preamble+'_rxdelta.png')
    
    plt.figure(4)
    for i in range(3): # RX loop
        plt.subplot(1,3,i+1)
        plt.title('TX phase delta vs RX')
        for j in range(4): # TX loop
            z= H[j,i+1]/H[j,0]    
            plt.plot(z.real,z.imag,c=colx[j],marker=symx[j],ms=10)
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
        plt.axis('equal')
        plt.axis([-1.2,1.2,-1.2,1.2]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid(True)
    
    plt.savefig(cal_name_preamble+'_txdelta.png')
    
    # compare extracted against emulated
    
    if (run_mode== 'emulation'):
        err_cal= G*(cal_mat_correction/cal_mat_correction[0,0])
        err_cal_flat= err_cal.flatten()
        Nflat = err_cal_flat.size
        plt.figure(5)
        plt.title('emulated cal* X extracted cal')
        
        for i in range(Nflat): # sensor loop
            plt.plot(err_cal_flat.real,err_cal_flat.imag,c=colx[i],marker=symx[i],ms=10)
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
        plt.axis('equal')
        plt.axis([-1.2,1.2,-1.2,1.2]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid(True)
    
    return
