# -*- coding: utf-8 -*-
"""
Created on Thu May 11 15:04:42 2017

@author: Apu
"""

import numpy as np
import cv2
from matplotlib import cm
    
class sts_class_camera_cv_capture():
    def __init__(self,sts_vars):
        
        self.sts_vars= sts_vars        
        self.pc_to_image_preamble()                
        self.cap = cv2.VideoCapture(1)
        self.test_car= np.load('..\\objectfiles\\test_car.npy')


    def pc_to_image_preamble(self):
        FOVx= np.deg2rad(self.sts_vars['FOVx'])
        FOVy= np.deg2rad(self.sts_vars['FOVy'])        
        OOVx= np.deg2rad(self.sts_vars['OOVx'])
        OOVy= np.deg2rad(self.sts_vars['OOVy'])        
        ORSx= self.sts_vars['ORSx']
        ORSy= self.sts_vars['ORSy']        
#        Ninv= self.sts_vars['Ninv']        
                
        self.Xextent= np.sin(FOVx)
        self.Yextent= np.sin(FOVy)

        self.RRSx= int((np.tan(FOVx)/np.tan(OOVx))*ORSx)
        self.RRSy= int((np.tan(FOVy)/np.tan(OOVy))*ORSy)            
        self.cmapo= np.array([2,1,0])                        
              
        return


    def pc_to_image_base(self,PC,bsize,res,bgval):
        
        # Compute resolution:
        
        nXres= np.round((bsize[1]-bsize[0])/res).astype('int')+1
        nZres= np.round((bsize[3]-bsize[2])/res).astype('int')+1

        # Create image place holder:

        rimg= (255*bgval+np.zeros((nZres,nXres,3))).astype('uint8')
        vimg= np.zeros((nZres,nXres))
        
        # Filter the image to stay in frame:
            
        filter_x= (PC[:,0]>=bsize[0])&(PC[:,0]<=bsize[1])
        filter_y= (PC[:,2]>=bsize[2])&(PC[:,2]<=bsize[3])
        
        PCf= PC[filter_x & filter_y,:]

        # Image points to pixel numbers:
                
        Lxy= np.round((PCf[:,np.array([0,2])]-bsize[np.array([0,2])])/res).astype('int')

        colx= cm.jet(PCf[:,3],bytes=True)[:,self.cmapo]
    
        inx= np.argsort(PCf[:,3])[::-1]
        
        rimg[Lxy[inx,0],Lxy[inx,1],:]= colx[inx][:,0:3]
        vimg[Lxy[inx,0],Lxy[inx,1],:]= PCf[:,3][inx][:,0:3]            
        
        return rimg,vimg


    def create_vimg_placeholder(self,bsize,res):
        
        # Compute resolution:
        
        nXres= np.round((bsize[1]-bsize[0])/res).astype('int')+1
        nZres= np.round((bsize[3]-bsize[2])/res).astype('int')+1

        # Create image place holder:

        pvimg= np.zeros((2*nZres,nXres),dtype='float')
        
        return pvimg


    def pc_to_image_pre_color(self,PC,bsize,res):
        
        # Compute resolution:
        
        nXres= np.round((bsize[1]-bsize[0])/res).astype('int')+1
        nZres= np.round((bsize[3]-bsize[2])/res).astype('int')+1

        # Create image place holder:

        vimg= np.zeros((nXres,nZres),dtype='float')
        
        # Filter the image to stay in frame:
            
        filter_x= (PC[:,0]>=bsize[0])&(PC[:,0]<=bsize[1])
        filter_y= (PC[:,2]>=bsize[2])&(PC[:,2]<=bsize[3])
        
        PCf= PC[filter_x & filter_y,:]

        # Image points to pixel numbers:
                
        Lxy= np.round((PCf[:,np.array([0,2])]-bsize[np.array([0,2])])/res).astype('int')
    
        inx= np.argsort(PCf[:,3])[::-1]
        
        vimg[nXres-1-Lxy[inx,1],Lxy[inx,0]]= PCf[inx,3]        
        
        return vimg


    def pre_color_to_image_plus_fixed_object(self,vimg,OSR,bsize,res,PC_fixed_object):

#        nXres= np.round((bsize[1]-bsize[0])/res).astype('int')+1
        nZres= np.round((bsize[3]-bsize[2])/res).astype('int')+1

        Lxy= np.round((PC_fixed_object[:,np.array([0,2])]-bsize[np.array([0,2])])/res).astype('int')

        col_fixed_object= np.array([0,165,255]).astype('uint8')
        
#        wcol=np.array([255,255,255]).astype('uint8')        
        wcol=np.array([192,192,192]).astype('uint8')        

#        rimg=cm.jet(vimg,bytes=True)[:,:,self.cmapo] 
        rimg=cm.gist_earth(1-vimg,bytes=True)[:,:,self.cmapo] 
        
        inx=np.where(vimg==0)                
        rimg[inx]= wcol

        rimg[nZres-1-Lxy[:,1],Lxy[:,0]]= col_fixed_object        
        
        rimgf= cv2.resize(rimg,None,fx=OSR,fy=OSR,interpolation=cv2.INTER_NEAREST)
        
        return rimgf


    def pre_color_to_image_grids_fixed_object(self,count,dstep,vimg,OSR,bsize,res,PC_fixed_object,GridPitch,lmat):
        
        ztop= bsize[3]+count*dstep        
        last_z_marki= np.mod(ztop,GridPitch)        
        last_z_label= np.round((ztop//GridPitch)*GridPitch).astype('int')
        
        zshift= np.round(last_z_marki*OSR/res).astype('int')

        zbottom= count*dstep
        zshift= np.round(np.mod(zbottom,GridPitch)*OSR/res).astype('int')
#        starting_zlabel= np.round(np.ceil(zbottom/GridPitch)*GridPitch).astype('int')
        starting_xlabel= np.round(bsize[0]).astype('int')        

        font_color= (40,40,40)        
        GridPitch_Pixel= np.round(GridPitch/res*OSR).astype('int')
        font = cv2.FONT_HERSHEY_SCRIPT_SIMPLEX
        
        frame_color= np.array([220,220,220]).astype('uint8')        
        
        GridPitch_Pixel= np.round(GridPitch/res*OSR).astype('int')
        
#        nXres= np.round((bsize[1]-bsize[0])/res).astype('int')+1
        nZres= np.round((bsize[3]-bsize[2])/res).astype('int')+1

        Lxy= np.round((PC_fixed_object[:,np.array([0,2])]-bsize[np.array([0,2])])/res).astype('int')

        col_fixed_object= np.array([0,165,255]).astype('uint8')
        
#        wcol=np.array([255,255,255]).astype('uint8')        
        wcol=np.array([192,192,192]).astype('uint8')        

#        rimg=cm.jet(vimg,bytes=True)[:,:,self.cmapo] 
        rimg=cm.gist_earth(1-vimg,bytes=True)[:,:,self.cmapo] 
        
        inx=np.where(vimg==0)                
        rimg[inx]= wcol

        # Adding fixed object

        rimg[nZres-1-Lxy[:,1],Lxy[:,0]]= col_fixed_object

        if (lmat.size!=0):
            rimg[lmat[2]:lmat[3],lmat[0]:lmat[1]]= wcol
            print('forcing the mask',lmat)
        
        rimgf= cv2.resize(rimg,None,fx=OSR,fy=OSR,interpolation=cv2.INTER_NEAREST)

        # Adding grid lines

        rimgf[zshift::GridPitch_Pixel,:,:]= frame_color
        rimgf[:,::GridPitch_Pixel,:]= frame_color
        
        Nzmarks= rimgf[zshift::GridPitch_Pixel,:,:].shape[0]
        Nxmarks= rimgf[:,::GridPitch_Pixel,:].shape[1]

        for i in range(Nzmarks):            
            zmark= np.round(last_z_label-i*GridPitch).astype('int')             
            cv2.putText(rimgf,str(zmark),(4,zshift+GridPitch_Pixel*i), font, 0.4,font_color,1,cv2.LINE_AA)

        for i in range(Nxmarks):            
            xmark= np.round(starting_xlabel+i*GridPitch).astype('int')             
            cv2.putText(rimgf,str(xmark),(GridPitch_Pixel*i,2*nZres*OSR-4), font, 0.4,font_color,1,cv2.LINE_AA)
        
        return rimgf


    def pre_color_to_image(self,vimg,OSR):
        
#        wcol=np.array([255,255,255]).astype('uint8')        
        wcol=np.array([192,192,192]).astype('uint8')        

#        rimg=cm.jet(vimg,bytes=True)[:,:,self.cmapo] 
        rimg=cm.gist_earth(1-vimg,bytes=True)[:,:,self.cmapo] 
        
        inx=np.where(vimg==0)                
        rimg[inx]= wcol
        
        rimgf= cv2.resize(rimg,None,fx=OSR,fy=OSR,interpolation=cv2.INTER_NEAREST)
        
        return rimgf


    def merge_pc_previous_image(self,pvimg,PC,kframe,dstep,bsize,res,bgval):

        vimg= self.pc_to_image_pre_color(PC,bsize,res)
    
        zshift= np.round(dstep/res).astype('int')
        
        nvimg= np.zeros_like(pvimg)
        
        nvimg[0:zshift]= vimg[0:zshift] # new portion at 0 index
        
        nvimg[-vimg.shape[0]:,:]= pvimg[-zshift-vimg.shape[0]:-zshift,:] # dead portion
        
        # select the pieces
        
        M1= vimg[zshift:,:]
        M2= pvimg[0:vimg.shape[0]-zshift,:]
        
        Mmax= self.pick_max_across_matrix_elements(M1,M2)
        nvimg[zshift:vimg.shape[0],:]= Mmax        
                        
        return nvimg


    def pick_max_across_matrix_elements(self,A,B):
        AB= np.vstack((A.flatten(),B.flatten()))
        ABpicked= np.amax(AB,axis=0)
        MaxPick= np.reshape(ABpicked,A.shape)
        
        return MaxPick
                
        
    def pc_to_image_topview(self,pimg,PC,PC_fixed_object,kframe,vel_det,vel_act,dstep,bsize,res,bgval,OSR,GridPitch):

        text_color= (0,165,255)
        font_size= 0.6
        font_color= (40,40,40)
        frame_color= (255,255,255)
        
        GridPitch_Pixel= np.round(GridPitch/res*OSR).astype('int')

        font = cv2.FONT_HERSHEY_SIMPLEX

        # filter fixed object


        filter_x= (PC_fixed_object[:,0]>=bsize[0])&(PC_fixed_object[:,0]<=bsize[1])
        filter_y= (PC_fixed_object[:,2]>=bsize[2])&(PC_fixed_object[:,2]<=bsize[3])
        
        PCfo= PC_fixed_object[filter_x & filter_y,:]
                
        # Compute resolution:
        
        nXres= np.round((bsize[1]-bsize[0])/res).astype('int')+1
        nZres= np.round((bsize[3]-bsize[2])/res).astype('int')+1

        # Create image place holder:

        rimg= (255*bgval+np.zeros((nXres,nZres,3))).astype('uint8')
        
        # Filter the image to stay in frame:
            
        filter_x= (PC[:,0]>=bsize[0])&(PC[:,0]<=bsize[1])
        filter_y= (PC[:,2]>=bsize[2])&(PC[:,2]<=bsize[3])
        
        PCf= PC[filter_x & filter_y,:]

        # Image points to pixel numbers:
                
        Lxy= np.round((PCf[:,np.array([0,2])]-bsize[np.array([0,2])])/res).astype('int')

#        colx= cm.afmhot((1-bgval)-(1-2*bgval)*PCf[:,3],bytes=True)[:,self.cmapo]
        colx= cm.gist_earth(1-PCf[:,3],bytes=True)[:,self.cmapo]
    
        inx= np.argsort(PCf[:,3])[::-1]
        
        rimg[nXres-1-Lxy[inx,1],Lxy[inx,0],:]= colx[inx][:,0:3]        

##
        nZres= np.round((bsize[3]-bsize[2])/res).astype('int')+1
        Lxy= np.round((PCfo[:,np.array([0,2])]-bsize[np.array([0,2])])/res).astype('int')
        col_fixed_object= np.array([0,165,255]).astype('uint8')
        rimg[nZres-1-Lxy[:,1],Lxy[:,0]]= col_fixed_object

##

        #print(OSR,nZres,nXres)
        rimgf= cv2.resize(rimg,(OSR*nZres,OSR*nXres),interpolation=cv2.INTER_NEAREST)

        # Mark Grids Lines
        
        rimgf[::GridPitch_Pixel,:,:]= 200
        rimgf[:,::GridPitch_Pixel,:]= 200

        cv2.rectangle(rimgf,(0,0),(nZres*OSR,nXres*OSR),frame_color,4)

        # Mark Grids Text

        No_Markings= nXres*OSR//GridPitch_Pixel
        
        for i in range(No_Markings+1):            
            zmark= '{:6.2f}'.format(i*GridPitch+bsize[2]+kframe*dstep)            
            cv2.putText(rimgf,str(i*GridPitch+bsize[0]),(GridPitch_Pixel*i,nZres*OSR-4), font, 0.4,font_color,1,cv2.LINE_AA)
            cv2.putText(rimgf,zmark,(4,nZres*OSR-GridPitch_Pixel*i), font, 0.4,font_color,1,cv2.LINE_AA)                

        cv2.putText(rimgf,'Frame #'+str(kframe),(10,24), font, font_size,text_color,2,cv2.LINE_AA)
        cv2.putText(rimgf,'Vehicle Velocity Detect='+format(vel_det,'6.2f')+' m/s',(10,64), font, font_size,text_color,2,cv2.LINE_AA)
        cv2.putText(rimgf,'Vehicle Velocity Actual='+format(vel_act,'6.2f')+' m/s',(10,104), font, font_size,text_color,2,cv2.LINE_AA)

        return rimg,rimgf

                        
    def take_snap(self):
        self.ret, self.cimg = self.cap.read()            
        return 


    def merge_radar_camera_views(self,rimg,cimg,alpha,voff,hoff):
        
        cemg= np.ones_like(rimg)*0    
        vshi= int((rimg.shape[0]-cimg.shape[0])/2+voff)
        hshi= int((rimg.shape[1]-cimg.shape[1])/2+hoff)

        cemg[vshi:vshi+cimg.shape[0],hshi:hshi+cimg.shape[1]]= cimg       
        mimg= np.round(alpha*rimg+(1-alpha)*cemg).astype('uint8')
          
        return mimg 


    def join_2_images(self,img1,img2,gapixel,iframe,imgscaling):

        imgx= cv2.resize(img1,None,fx=imgscaling,fy=imgscaling,interpolation=cv2.INTER_NEAREST)

        font_size= 1.2
        font = cv2.FONT_HERSHEY_SIMPLEX
        font_color= (0,165,255)


        N1= imgx.shape
        N2= img2.shape
        
        Ny= max(N1[0],N2[0])
        Nx= np.amax(N1[1]+N2[1]+gapixel)
        
        imc= 255+np.zeros((Ny,Nx,3)).astype('uint8')
        
        imc[-1-N1[0]:-1,0:N1[1],:]= imgx
        imc[0:Ny,N1[1]+gapixel:N1[1]+gapixel+N2[1],:]= img2

        cv2.putText(imc,'Frame #'+str(iframe),(20,N2[0]-20), font, font_size,font_color,2,cv2.LINE_AA)
        
        return imc
        