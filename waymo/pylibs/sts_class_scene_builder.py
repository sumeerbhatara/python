# -*- coding: utf-8 -*-
"""
Created on Tue May 16 09:11:33 2017

@author: Apu
"""

import numpy as np
from pylibs import sts_vector as sts_vector

class scene_builder_object:
    def __init__(self,obj_dict,P,F,RS,key_self_include):
        
        self.Obj_Moving= ['Sphere','Car','Jeep','Car','Jeep','Car','Car'] # first is reference object
        self.Vel_Moving= np.array([[0,0,0],[0,0,10],[0,0,-10],[-7,0,0],[10,0,0],[0,0,20],[0,0,-20]])
        self.Loc_Moving= np.array([[-2.3,0,0],[-2.3,0,40],[+2.3,0,45],[50,0,110],[-67,0,110],[-2.3,0,80],[+2.3,0,150]])
        self.Rot_Moving= np.array([0,0,180,90,270,0,180])
        self.Mat_Moving= np.array([0.02,0.02,0.02,0.02,0.02,0.02,0.02])
        self.obj_dict= obj_dict
        self.P= P
        self.F= F
        self.T= 20
        self.vinit= 10
        self.vfina= 2
        
        
        self.N_Moving= len(self.Obj_Moving)
        
        self.Prot=[]
        VertCount=0
        self.Fo= np.zeros((0,3)).astype('int')
        self.Ro= np.array([])

        if (key_self_include==1):
            self.count_start=0
        elif (key_self_include==0):
            self.count_start=1
            
        for k in range(self.count_start,self.N_Moving):
            kname= self.Obj_Moving[k]
            self.Prot.append(sts_vector.rotate_around_vector(np.array([0,1,0]),self.Rot_Moving[k],self.obj_dict[kname][0]))
            self.Fo= np.vstack((self.Fo,self.obj_dict[kname][1]+VertCount))
            VertCount = VertCount+self.obj_dict[kname][0].shape[0]
            self.Ro= np.append(self.Ro,self.obj_dict[kname][2]*np.ones(self.obj_dict[kname][1].shape[0]))

        self.Fscene= np.vstack((self.F,self.Fo+self.P.shape[0]))
        self.SurfRes= np.append(RS,self.Ro) 
           
        return


    def model_car_from_start(self,t,T,vmax,vste):
        omega= 2*np.pi/T

        if (t<=T):
            loc= (vmax/2)*(t-np.sin(omega*t)/omega)
            vel= (vmax/2)*(1-np.cos(omega*t))
        else:
            loc= (vmax/2*T)+vste*(t-T)
            vel= vste
        
        return loc,vel                              


    def compute_scene(self,t):
        
        loc,vel= self.model_car_from_start(t,self.T,self.vinit,self.vfina)

        self.Vel_Self= vel

        self.Self_Loc= np.array([0,0,loc])

        Po= np.zeros((0,3))
              
        for k in range(self.count_start,self.N_Moving,1):            
            if (k==0):             
                Prot_mov= self.Prot[k-self.count_start]+self.Loc_Moving[k,:]+self.Self_Loc+np.array([0,0,3])
            else:
                Prot_mov= self.Prot[k-self.count_start]+self.Loc_Moving[k,:]+self.Vel_Moving[k,:]*t
                
            Po= np.vstack((Po,Prot_mov))
    
        self.Pscene= np.vstack((self.P,Po))
        
        return 

