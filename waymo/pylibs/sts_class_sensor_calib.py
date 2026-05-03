# -*- coding: utf-8 -*-
"""
Created on Tue May 16 09:11:33 2017

@author: Apu
"""

import numpy as np
import networkx as nx
from pylibs import sts_cal_utils as sts_cal_utils
import matplotlib.pyplot as plt

class cal_object:
    def __init__(self,Nrow,Ncol,delta,vth):
        self.Gmain,self.brx_dat_fft_hist= sts_cal_utils.set_main_graph(Nrow,Ncol)
        self.Gsubs= nx.DiGraph()
        self.Nrow= Nrow
        self.Ncol= Ncol
        self.delta= delta
        self.vth= vth
        self.Asize= (Nrow,Ncol)

        x= np.zeros((2*Nrow-1,2*Ncol-1)).astype('int')

        #self.f0 = plt.figure(num = 8000, figsize = (10, 7))#, dpi = 100)
        #self.f0.suptitle("Lighting Matrix", fontsize=10)
        self.im= plt.matshow(x,vmin=0,vmax=20,cmap='afmhot_r')


    def update_cal_graph(self,datain):        
        valus_group,indx_uniq,datam_dB= sts_cal_utils.pick_high_signal_region(datain,self.delta,self.vth,self.Asize)

                
        if (len(valus_group)!=0):
            print('Graph Lighted')
            print()
            
            try:
                Gsubs= sts_cal_utils.populate_current_graph(datam_dB,datain,valus_group,indx_uniq,self.delta,self.Asize)
            except:
                Gsubs= nx.DiGraph()
                print('Failed to extract sub graph')
            Ni,Ei,Gmain_ret= sts_cal_utils.merge_graphs(self.Gmain,Gsubs)
            self.Gmain= Gmain_ret.copy()
        else:
            print('Graph Not lighted - move board / check power')
            print()

        return

    def update_graph_matrix(self,datax):

        self.im.set_data(datax)
        #self.f0.canvas.draw()
        #self.f0.canvas.flush_events()
            
        return
        