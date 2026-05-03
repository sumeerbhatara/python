# -*- coding: utf-8 -*-
"""
Created on Sun May 14 11:38:50 2017

@author: Apu
"""

from matplotlib import pyplot as plt
import numpy as np
import matplotlib.lines as mlines
from pylibs import sts_matplotlib as sts_matplotlib
        
class sts_class_viz_2d_plot:
    def __init__(self,nRfft,nTX,nRX,Rfft,Vth,ref_inx):

        colx,symx= sts_matplotlib.set_good_colors_markers()
        
        self.nRfft= nRfft
        self.nTX= nTX       
        self.Rfft= Rfft
        self.nRX= nRX
                                
        self.f0 = plt.figure(num = 8000, figsize = (18, 8))#, dpi = 100)
        self.f0.suptitle("FFT, Running Stats, Graph", fontsize=12)
        #self.f0.tight_layout()
        
        ax_ic0 = plt.subplot2grid((3, 4), (0, 0),colspan=2, rowspan=1)
        ax_ic1 = plt.subplot2grid((3, 4), (0, 2),colspan=2, rowspan=1)
        ax_ic2 = plt.subplot2grid((3, 4), (1, 0),colspan=2, rowspan=1)
        ax_ic3 = plt.subplot2grid((3, 4), (1, 2),colspan=2, rowspan=1) 
        ax_grp = plt.subplot2grid((3, 4), (2, 0),colspan=4, rowspan=1) 
        
        ax_ic0.set_title('IC0: FFT', fontsize=10)
        ax_ic1.set_title('IC1: FFT', fontsize=10)
        ax_ic2.set_title('IC2: FFT', fontsize=10)
        ax_ic3.set_title('IC3: FFT', fontsize=10)
        ax_grp.set_title('Graph Filling', fontsize=10)

        ax_ic0.set_xlim(0, self.Rfft[-1])
        ax_ic0.set_ylim(Vth-20,Vth+30)
        ax_ic1.set_xlim(0, self.Rfft[-1])
        ax_ic1.set_ylim(Vth-20,Vth+30)
        ax_ic2.set_xlim(0, self.Rfft[-1])
        ax_ic2.set_ylim(Vth-20,Vth+30)
        ax_ic3.set_xlim(0, self.Rfft[-1])
        ax_ic3.set_ylim(Vth-20,Vth+30)
                
        ax_ic0.grid(True)               
        ax_ic1.grid(True)               
        ax_ic2.grid(True)               
        ax_ic3.grid(True)
                                      
        yfft= np.zeros((Rfft.size,self.nRX)) 

        self.line_ax_ic0 = ax_ic0.plot(self.Rfft,yfft[:,0:4],  '-o',lw=2,ms=8,alpha=0.7)
        self.line_ax_ic1 = ax_ic1.plot(self.Rfft,yfft[:,4:8],  '-o',lw=2,ms=8,alpha=0.7)
        self.line_ax_ic2 = ax_ic2.plot(self.Rfft,yfft[:,8:12], '-o',lw=2,ms=8,alpha=0.7)
        self.line_ax_ic3 = ax_ic3.plot(self.Rfft,yfft[:,12:16],'-o',lw=2,ms=8,alpha=0.7)
                              
        l10 = mlines.Line2D([0,self.Rfft[-1]], [Vth,Vth],color='xkcd:cyan',lw=4,alpha=0.7)
        l20 = mlines.Line2D([ref_inx[0],ref_inx[0]], [Vth-20,Vth+20],color='xkcd:cyan',lw=4,alpha=0.7)        
        l11 = mlines.Line2D([0,self.Rfft[-1]], [Vth,Vth],color='xkcd:cyan',lw=4,alpha=0.7)
        l21 = mlines.Line2D([ref_inx[1],ref_inx[1]], [Vth-20,Vth+20],color='xkcd:cyan',lw=4,alpha=0.7)        
        l12 = mlines.Line2D([0,self.Rfft[-1]], [Vth,Vth],color='xkcd:cyan',lw=4,alpha=0.7)
        l22 = mlines.Line2D([ref_inx[2],ref_inx[2]], [Vth-20,Vth+20],color='xkcd:cyan',lw=4,alpha=0.7)        
        l13 = mlines.Line2D([0,self.Rfft[-1]], [Vth,Vth],color='xkcd:cyan',lw=4,alpha=0.7)
        l23 = mlines.Line2D([ref_inx[3],ref_inx[3]], [Vth-20,Vth+20],color='xkcd:cyan',lw=4,alpha=0.7)        
        
        ax_ic0.add_line(l10)
        ax_ic0.add_line(l20)
        ax_ic1.add_line(l11)
        ax_ic1.add_line(l21)
        ax_ic2.add_line(l12)
        ax_ic2.add_line(l22)
        ax_ic3.add_line(l13)
        ax_ic3.add_line(l23)

        ax_ic0.legend(['RX00','RX01','RX02','RX03'],loc=1)               
        ax_ic1.legend(['RX04','RX05','RX06','RX07'],loc=1)               
        ax_ic2.legend(['RX08','RX09','RX10','RX11'],loc=1)               
        ax_ic3.legend(['RX12','RX13','RX14','RX15'],loc=1)
        
        Nrow=4
        Ncol=32
        x= np.zeros((2*Nrow-1,2*Ncol-1)).astype('int')
        self.im= ax_grp.imshow(x,vmin=0,vmax=20,cmap='afmhot_r')

        return
        
    def run(self,data_sp,G):
                
        for i in range(4):
            self.line_ax_ic0[i].set_data(self.Rfft,data_sp[:,i])
            self.line_ax_ic1[i].set_data(self.Rfft,data_sp[:,i+4])
            self.line_ax_ic2[i].set_data(self.Rfft,data_sp[:,i+8])
            self.line_ax_ic3[i].set_data(self.Rfft,data_sp[:,i+12])

        self.im.set_data(G)

        self.f0.canvas.draw()
        self.f0.canvas.flush_events()
                                
        return