# -*- coding: utf-8 -*-
"""
Created on Mon Oct  9 19:38:19 2017

@author: Apu
"""
#from mayavi import mlab
import numpy as np

def show_mesh_view(T,L,sts_vars):
    
#    mlab.figure(bgcolor=(0.7,0.7,0.7), fgcolor=(0.,0.,0.))
    fig = mlab.figure(size=(1024,768))
    mlab.triangular_mesh(L[:,0],L[:,1],L[:,2],T,colormap='jet',mode='point',scalars=L[:,1],representation='surface',scale_factor=0.1)
#    mlab.triangular_mesh(L[:,0],L[:,1],L[:,2],T,colormap='jet',mode='point',scalars=RS,representation='surface',scale_factor=0.1)

    mlab.text3d(0,0,10,'10m',scale=0.1)
    mlab.text3d(0,0,20,'20m',scale=0.1)
    mlab.text3d(0,0,30,'30m',scale=0.1)
    mlab.text3d(0,0,40,'40m',scale=0.1)
    mlab.text3d(0,0,50,'50m',scale=0.1)
    mlab.text3d(0,0,60,'60m',scale=0.1)
    mlab.text3d(0,0,70,'70m',scale=0.1)
    mlab.text3d(0,0,80,'80m',scale=0.1)
    mlab.text3d(0,0,90,'90m',scale=0.1)
    mlab.text3d(0,0,100,'100m',scale=0.1)    
    
    S1=1; S2=100; P1,P2,L1,L2,L3,L4,Bf= mayavi_box_create(S1,S2,sts_vars)
    colorg = (0.1,0.1,0.1)
  
    mlab.plot3d(L1[:,0],L1[:,1],L1[:,2],line_width=1,tube_radius=None,color=colorg)
    mlab.plot3d(L2[:,0],L2[:,1],L2[:,2],line_width=1,tube_radius=None,color=colorg)
    mlab.outline(color=(0.8,0.8,0.8),extent=Bf.tolist(),line_width=1) 
#    mlab.view(47.1,168.8,68.9,(-6.3,-7.8,53.2))
#    mlab.roll(-2)

    mlab.view(152.09832378150318,161.85017341638505,44.392179451198949,(10.29371063,  -6.07788461,  48.26749494))
    mlab.roll(1.5012071790651889)
    
    return   


def show_pointcloud(Q,R,sts_vars):
    from mayavi import mlab
    
    x= Q[:,0]; y= Q[:,1]; z= Q[:,2]
    u= R[:,0]; v= R[:,1]; w= R[:,2]
    
#    mlab.figure(size=(1600,900))
    
    S1=1; S2=100; P1,P2,L1,L2,L3,L4,Bf=mayavi_box_create(S1,S2,sts_vars)
    colorg = (0.1,0.1,0.1)
    
    mlab.figure(size=(1080,720))
    tm=mlab.points3d(x,y,z,0.2-0*np.exp(-(y+1)),scale_factor=0.02,scale_mode='none',opacity=0.2,mode='sphere')
    tm=mlab.points3d(u,v,w,1-np.exp(-(v+1)),scale_factor=0.02,scale_mode='none',opacity=1,mode='sphere')
    
    mlab.text3d(0,0,10,'10m',scale=0.2)
    mlab.text3d(0,0,20,'20m',scale=0.2)
    mlab.text3d(0,0,30,'30m',scale=0.2)
    mlab.text3d(0,0,40,'40m',scale=0.2)
    mlab.text3d(0,0,50,'50m',scale=0.2)
    mlab.text3d(0,0,60,'60m',scale=0.2)
    mlab.text3d(0,0,70,'70m',scale=0.2)
    mlab.text3d(0,0,80,'80m',scale=0.2)
    mlab.text3d(0,0,90,'90m',scale=0.2)
    mlab.text3d(0,0,100,'100m',scale=0.2)    
        
#    for k in range(R.shape[0]):
#        mlab.text3d(v[k]+1.0,-1.6,u[k],str(int(round(w[k])))+' m/s',scale=0.4,color=(1,1,0))
    mlab.plot3d(L1[:,0],L1[:,1],L1[:,2],line_width=1,tube_radius=None,color=colorg)
    mlab.plot3d(L2[:,0],L2[:,1],L2[:,2],line_width=1,tube_radius=None,color=colorg)
    mlab.outline(tm,color=(0.8,0.8,0.8),extent=Bf.tolist(),line_width=1) 

    mlab.view(47.1,168.8,68.9,(-6.3,-7.8,53.2))
    mlab.roll(-2)
    
    return


def mayavi_box_create(S1,S2,sts_vars):

    FOVx,FOVy,= sts_vars['FOVx'],sts_vars['FOVy']

    sheight=0
    
    ax= np.tan(np.deg2rad(FOVx)); ay= np.tan(np.deg2rad(FOVy))    
    
    P1=np.array([[-S1*ax,-sheight,S1],[S1*ax,-sheight,S1],[S1*ax,S1*ay,S1],[-S1*ax,S1*ay,S1],[-S1*ax,-sheight,S1]])
    P2=np.array([[-S2*ax,-sheight,S2],[S2*ax,-sheight,S2],[S2*ax,S2*ay,S2],[-S2*ax,S2*ay,S2],[-S2*ax,-sheight,S2]])
    L1=np.array([[-S1*ax,-sheight,S1],[-S2*ax,-sheight,S2]])
    L2=np.array([[S1*ax,-sheight,S1],[S2*ax,-sheight,S2]])
    L3=np.array([[S1*ax,S1*ay,S1],[S2*ax,S2*ay,S2]])
    L4=np.array([[-S1*ax,S1*ay,S1],[-S2*ax,S2*ay,S2]])    
    #Bf= np.array([-S2*ax,S2*ax,-sheight,S2*ay,S1,S2])
    Bf= np.array([-4,4,-sheight,-sheight+0.01,0,S2])
    
    return P1,P2,L1,L2,L3,L4,Bf
