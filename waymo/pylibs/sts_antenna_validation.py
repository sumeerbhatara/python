# -*- coding: utf-8 -*-
"""
Created on Tue Feb  5 22:08:30 2019

@author: Apu
"""

import sys

sys.path.append("..")
import numpy as np
import matplotlib.pyplot as plt
from pylibs import sts_matplotlib
from pylibs import sts_beamformer as sts_beamformer
from scipy import interpolate

def create_custom_angles(Azmax,Elmax,Naz,Nel,AzCstep,ElCstep,en_plot):

    LuvC,LuvF,NazC,NelC,NazF,NelF= sts_beamformer.comp_direction_vectors(Azmax,Elmax,AzCstep,ElCstep,AzCstep,ElCstep,en_plot)
    theta= np.rad2deg(np.arccos(LuvC[:,2]))
    phi = np.rad2deg(np.arctan2(LuvC[:,1],LuvC[:,0]))
    cust_angles= np.vstack((theta,phi)).T

    azrange= np.linspace(-Azmax,Azmax,Naz)
    elrange= np.linspace(-Elmax,Elmax,Nel)

    return cust_angles,azrange,elrange

def load_hfss_pattern_data(rev,blocktx,fpath,tail,Nrx,Naz,Nel,cust_angles):

    pat= np.zeros((Nrx,Naz*Nel))
    
    for i in range(Nrx):
        fname= rev+blocktx[i]+tail
        print(i,fname)
        data= np.loadtxt(fpath+fname,skiprows=1,delimiter=',')
        data= data[:,1:]
        
        dshape= data.shape
        x= np.linspace(-180,180,dshape[1])
        inx= np.arange(dshape[1],dtype='int')
        
        y= np.linspace(-45,45,dshape[0])
        iny= np.arange(dshape[0],dtype='int')
        
        fx = interpolate.interp1d(x,inx)
        fy = interpolate.interp1d(y,iny)
        
        xinx= fx(cust_angles[:,1].round()).astype('int')
        yinx= fy(cust_angles[:,0].round()).astype('int')
        
        pat[i,:]= data[yinx,xinx]

    return pat


def flip_hfss_pattern_data(Nrx,Naz,Nel,pat):
    
    patf= pat.reshape(Nrx,Naz,Nel)[:,::1,::-1].reshape(Nrx,Naz*Nel)

    return patf


def visualize_pattern(figno,ptx,prx,Naz,Nel,Ntx,Nrx):

    plt.figure(figno)
    
    titlex= ['TX0/RX0','TX0/RX1','TX0/RX2','TX0/RX3',
     'TX3/RX0','TX3/RX1','TX3/RX2','TX3/RX3',
     'TX2/RX0','TX2/RX1','TX2/RX2','TX2/RX3',
     'TX1/RX0','TX1/RX1','TX1/RX2','TX1/RX3']
    
    count=1
    
    pdBdata= np.zeros((Nel,Naz,Ntx*Nrx),dtype='float')
    
    for i in range(Ntx):
        for j in range(Nrx):
            plt.subplot(Ntx,Nrx,count)
    
            ptot= prx[j,:]+ptx[i,:]
            #ptot= ptx[i,:]
            
            ptot2d= ptot.reshape(Naz,Nel)
            
            pdB= ptot2d.T
            
            print(pdB.shape)
            
            pdBdata[:,:,count-1]= pdB
            pdBn= pdB-np.amax(pdB)
            plt.title(titlex[count-1]+' MaxValue= '+str(np.amax(pdB).round(1)))
            plt.imshow(pdBn,vmin=-10,vmax=0,cmap='jet',extent=[-40,40,-10,10])
            plt.grid(True)
            count +=1
    
    plt.figure(4)
    pdBn= np.tile(np.linspace(0,-10,Naz),(Nel,1))
    cax= plt.imshow(pdBn,vmin=-10,vmax=0,cmap='jet',extent=[-40,40,-10,10])
    plt.grid(True)
    cbar = plt.colorbar(cax,orientation='horizontal',fraction=0.5)

    return pdBdata

def visualize_pattern_cw(figno,pdB,iterlist,N,key):

    if (key==0):
        pltcol=N//4
    else:
        pltcol=4
        
        
    plt.figure(figno)
        
    count=0
        
    for i in range(N):
            plt.subplot(4,pltcol,count+1)    
            pdBn= pdB[:,:,i]-np.amax(pdB[:,:,i])
            plt.title(iterlist[i][0]+' '+iterlist[i][1]+'GHz. MaxValue= '+str(np.amax(pdB[:,:,i]).round(1)))
            plt.imshow(pdBn,vmin=-10,vmax=0,cmap='jet',extent=[-40,40,-10,10])
            plt.grid(True)
            count +=1

    return 


def create_iterlist(txlist,freqlist):

    iterlist=[]
    for tx in txlist:
        for freq in freqlist:
            iterlist.append([tx,freq])
    
    N= len(freqlist)*len(txlist)

    return iterlist,N                