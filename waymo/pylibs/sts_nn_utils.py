# -*- coding: utf-8 -*-
"""
Created on Tue Nov 21 17:49:49 2017

@author: Apu
"""
import numpy as np
from pylibs import sts_cad_modeling as sts_cad_modeling
from pylibs import sts_cad_visualization as sts_cad_visualization
import matplotlib.pyplot as plt


def create_nn_label(vis_Ey,Label_Threshold,V,TF,Rloc,delta_A):
    size_labels=[]

    vis_Ey_max= np.amax(vis_Ey)
        
    for k in range(Label_Threshold.size):        
        vis_th= vis_Ey_max/Label_Threshold[k]        
        label_inx= np.where(vis_Ey>vis_th)[0]    
        PCall= np.zeros((label_inx.size,4),dtype='float16')        
        PCall[:,0:3]= np.mean(V[TF,:],axis=1)[label_inx,:]
        PCall[:,3]= vis_Ey[label_inx]/vis_Ey_max        
        Size_Ext= np.amax(PCall[:,0:3],axis=0)-np.amin(PCall[:,0:3],axis=0)        
        Size_Ext_Deg= np.rad2deg(2*np.arctan(0.5*Size_Ext/Rloc))        
        size_labels.append(np.round((Size_Ext_Deg[0:2]/delta_A)).astype('int'))

    return PCall,size_labels   


def label_formulas(PCall,Rloc,delta_A):
    
    Size_Ext= np.amax(PCall[:,0:3],axis=0)-np.amin(PCall[:,0:3],axis=0)
    
    Size_Ext_Deg= np.rad2deg(2*np.arctan(0.5*Size_Ext/Rloc))
    
    size_labels= np.round((Size_Ext_Deg[0:2]/delta_A)).astype('int')

    return size_labels   


def create_size_label(s_rcs_image,Ms,iframe,Label_Threshold,Rloc,delta_A,sts_vars):
    
    PR= sts_cad_modeling.convert_to_antenna_view(s_rcs_image['V'],Ms,sts_vars['UI_FRAME_NO'])
    PCall,size_labels= create_nn_label(s_rcs_image['visfun'],Label_Threshold,PR,s_rcs_image['TF'],Rloc,delta_A)
    
    if (sts_vars['En_Plots']=='Y'):
        PV= np.mean(PR[s_rcs_image['TF']],axis=1)
        sts_cad_visualization.show_pointcloud(PR[0:2,:],PV,sts_vars)
        plt.figure(3456)
        plt.plot(PCall[:,0],PCall[:,1],'ro',ms=8,alpha=1.0)
        plt.plot(PR[::40,0],PR[::40,1],'b.',alpha=0.1)
        plt.axis('equal')
        plt.grid('on')

    string_label= '_'+format(size_labels[0],'02d')+'_'+format(size_labels[1],'02d')

    return PCall,size_labels,string_label


def gen_iterator(Iterx):
    
    Nvals= [1]+[Iterx[i].size for i in range(len(Iterx))[::-1]]
    Nvalc= np.cumprod(Nvals)    
    k= np.arange(0,Nvalc[-1],1)    
    A= np.zeros((len(Iterx),Nvalc[-1]),dtype='int')    
    for i in range(Nvalc.size-1):
        A[i,:]=np.mod(np.floor(k/Nvalc[i]).astype('int'),Nvals[i+1])
    
    B= np.fliplr(A.T)
    
    H= np.zeros((Nvalc[-1],len(Iterx)))
    for i in range(len(Iterx)):    
        H[:,i]= Iterx[i][B[:,i]]    
    
    return H
