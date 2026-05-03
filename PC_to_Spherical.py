# -*- coding: utf-8 -*-
"""
Created on Tue Mar  3 23:01:10 2020

@author: User
"""

import numpy as np

def compute_theta_phi(PC,inx):
    """ 
    Computes theta, phi as per spherical co-ordinate system, given point cloud as per Steradian xyz system
  
    Parameters: 
    PC (float): NXM point cloud file 
    inx: np.array of size which tells the location of x,y,z co-ordinates
    
    Returns: 
    theta: theta of the spherical co-ordinate system 
    phi: phi of the spherical co-ordinate system 

    Reference: 
    https://en.wikipedia.org/wiki/Spherical_coordinate_system
    https://in.mathworks.com/help/driving/ug/coordinate-systems.html
    
    """
        
    Pxyz= PC[:,inx] # slices the PC for x,y,z columns
    
    Uxyz= Pxyz[:,np.array([2,0,1])] # mapping [x,y,z] Standard= [z,x,y] of Steradian
    
    rho= np.linalg.norm(Uxyz[:,0:2],axis=1) # compute rho
    
    theta= np.arctan2(rho,Uxyz[:,2]) # rho and z gives theta
    #theta= np.arccos(Uxyz[:,2]/rho) # rho and z gives theta
    phi= np.arctan2(Uxyz[:,1],Uxyz[:,0]) # y and x gives phi
        
    return theta,phi


# Main
    
PC= np.random.randn(5,3)

PC= np.array([[1,0,0],[0,1,0],[0,0,-1],[1,np.sqrt(2),1],[1,-1,0],[-1,1,0],[-1,-1,0],[1,1,np.sqrt(2)],[1,20,1]])
inx= np.array([0,1,2])

theta,phi= compute_theta_phi(PC,inx)

print(np.rad2deg(np.vstack((phi,theta)).T))