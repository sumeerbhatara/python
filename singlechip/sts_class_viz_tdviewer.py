# -*- coding: utf-8 -*-
"""
Created on Sun May 14 11:38:50 2017

@author: Apu
"""
import sys

sys.path.append("..")

from matplotlib import pyplot as plt
import sts_matplotlib as sts_matplotlib
import numpy as np
import matplotlib.lines as mlines

class viz_basic_viewer:

    def __init__(self,R1,R2,raxis,Ntsamp,Nc1,Nc2,xVline,txrxsel,Nframes):

        self.Nc1= Nc1
        self.Nc2= Nc2       
        self.R1=R1
        self.R2=R2
        self.Ntsamp= Ntsamp
        self.taxis= np.arange(self.Ntsamp)
        
        self.f0 = plt.figure(num = 8000, figsize = (16, 9))#, dpi = 100)
        self.f0.suptitle("Time Domain Viewer", fontsize=10)
        self.f0.tight_layout()
        
        ax_bf = plt.subplot2grid((2, 2), (0, 0),colspan=1, rowspan=1) # min / Max power
        ax_ss = plt.subplot2grid((2, 2), (0, 1),colspan=1, rowspan=1) # FFT spectrum
        ax_pc = plt.subplot2grid((2, 2), (1, 0),colspan=2, rowspan=2) # time domain
                        
        y1= np.zeros((self.R1.size,Nc1))
        y2= np.zeros((self.R2.size,Nc2))
                
        self.line0 = ax_bf.plot(self.R1,y1,'-',lw=2,ms=2,alpha=1)        
        self.line1 = ax_ss.plot(self.R2,y2,'-',lw=2,ms=2,alpha=1)

        ax_ss.axvline(xVline,color='magenta',alpha=0.4,lw=2)


        ax_bf.set_title('Time Series', fontsize=8)
        ax_ss.set_title('FFT dB20', fontsize=8)        
        ax_bf.set_xlim(0,Nframes)
        ax_bf.set_ylim(-100,-10)

        ax_ss.set_xlim(0, self.R2[-1])
        ax_ss.set_ylim(-80, -10)
        ax_bf.grid(True)               
        ax_ss.grid(True)
        ax_bf.legend(['MAX','MIN'],loc=1)               
        ax_ss.legend(txrxsel,loc=1,fontsize=8)               

        ax_bf.set_xlabel('Frames',fontsize=8)
        ax_bf.set_ylabel('dBm',fontsize=8)

        ax_ss.set_xlabel('Range Bin',fontsize=8)
        ax_ss.set_ylabel('Strength (dBm)',fontsize=8)

        ax_pc.set_title('Time Domain Data', fontsize=8)
        ax_pc.set_ylim(-2400,+2400)
        ax_pc.set_xlim(0,Ntsamp)         
        ax_pc.grid(True)
        ax_pc.set_xlabel('Samples',fontsize=8)
        ax_pc.set_ylabel('Code',fontsize=8)
        
        y3= np.zeros((self.Ntsamp,Nc2))                
        self.line2 = ax_pc.plot(self.taxis,y3,'-',lw=2,ms=2,alpha=0.6)        

        ax_pc.legend(txrxsel,loc=2,fontsize=8) 
        ax_pc.axhline(-2048,color='magenta',alpha=0.4,lw=2)
        ax_pc.axhline(+2047,color='magenta',alpha=0.4,lw=2)
        
        ax_sssec = ax_ss.twiny()
        ax_sssec.set_xlim(raxis[0], raxis[-1])
        ax_sssec.set_zorder(-100)
        ax_sssec.set_xlabel('Range (m)',fontsize=8)
        
        return

        
    def run(self,data1,data2,data3):
        
        
        for k in range(self.Nc1):
            self.line0[k].set_data(data1[:,0],data1[:,k+1])
            
        for k in range(self.Nc2):
            self.line1[k].set_data(self.R2,data2[:,k])
            self.line2[k].set_data(self.taxis,data3[:,k])
                        
        self.f0.canvas.draw()
        self.f0.canvas.flush_events()
                                
        return