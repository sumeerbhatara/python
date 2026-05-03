# -*- coding: utf-8 -*-
"""
Created on Sat Oct 14 09:41:35 2017

@author: Apu
"""
import numpy as np

def convert_to_global(L,un,ue):
    """ Setting Antenna Parameters based on UI
        Lc= convert_to_global(L,un,ue)
        
        Converts a given Nx3 matrix which represents points from its own local to global co-ordinate system
        
        Parameters:
        
        L= Nx3 point collection
        un= unit normal to the plane containing L
        ue= unit elevation of the plane contaning L
        
        Lc= L expressed in global co-ordinate
        
    """

    # Calculate the azimuth vector from elevation & normals

    ua= np.cross(ue,un)
    
#    RM= np.vstack((ua,ue,un)).T

    RM= np.vstack((ua,ue,un))
    
#    Lc= np.dot(RM,L.T)

    Lc= np.dot(L,RM)
        
    return Lc


def get_rotated_point_set(L,ROT,SHI):
    import math as m
    
    angx= np.deg2rad(ROT[0])
    angy= np.deg2rad(ROT[1])
    angz= np.deg2rad(ROT[2])

    sx= m.sin(angx)
    cx= m.cos(angx)
    sy= m.sin(angy)
    cy= m.cos(angy)
    sz= m.sin(angz)
    cz= m.cos(angz)

    Rx= np.array([[1, 0, 0],[0, cx, -sx],[0, sx, cx]])
    Ry= np.array([[cy, 0, sy],[0, 1, 0],[-sy, 0, cy]])
    Rz= np.array([[cz, -sz, 0],[sz, cz, 0],[0, 0, 1]])

    if   ((ROT[0]==0)&(ROT[1]==0)&(ROT[2]==0)): #000
        Lshi= L+SHI[None,:]
    elif ((ROT[0]==0)&(ROT[1]==0)&(ROT[2]!=0)): #001
        Lrot= np.dot(L,Rz.T)
        Lshi= Lrot+SHI[None,:]
    elif ((ROT[0]==0)&(ROT[1]!=0)&(ROT[2]==0)): #010
        Lrot= np.dot(L,Ry.T)
        Lshi= Lrot+SHI[None,:]
    elif ((ROT[0]!=0)&(ROT[1]==0)&(ROT[2]==0)): #100
        Lrot= np.dot(L,Rx.T)
        Lshi= Lrot+SHI[None,:]
    elif ((ROT[0]==0)&(ROT[1]!=0)&(ROT[2]!=0)): #011
        Lrot= np.dot(np.dot(L,Ry.T),Rz.T)
        Lshi= Lrot+SHI[None,:]
    elif ((ROT[0]!=0)&(ROT[1]!=0)&(ROT[2]==0)): #110
        Lrot= np.dot(np.dot(L,Rx.T),Ry.T)
        Lshi= Lrot+SHI[None,:]
    elif ((ROT[0]!=0)&(ROT[1]==0)&(ROT[2]!=0)): #101
        Lrot= np.dot(np.dot(L,Rx.T),Rz.T)
        Lshi= Lrot+SHI[None,:]
    else:                                       #111    
        Lrot= np.dot(np.dot(np.dot(L,Rx.T),Ry.T),Rz.T)
        Lshi= Lrot+SHI[None,:]

    return Lshi

def rotate_around_vector(uR,angx,P):

    if (angx!=0):    
        ang= np.deg2rad(angx)
        
        # Compute K matrix:
        
        K= np.array([[0,-uR[2],uR[1]],[uR[2],0,-uR[0]],[-uR[1],uR[0],0]])    
        
        I= np.eye(3)
        R= I + np.sin(ang)*K + (1-np.cos(ang))*np.dot(K,K)
    
        Prot= np.dot(P,R.T)
    else:
        Prot= np.copy(P)       
        
    return Prot

def rotate_around_vector_tensor(uR,angx,P):

    angx= np.deg2rad(angx)
        
    K= np.array([[0,-uR[2],uR[1]],[uR[2],0,-uR[0]],[-uR[1],uR[0],0]])    
    
    I= np.eye(3)

    D1= np.sin(angx)[:,None,None]*K[None,:,:]
    D2= (1-np.cos(angx))[:,None,None]*np.dot(K,K)[None,:,:]
    D3= I[None,:,:]
    D= D1+D2+D3
    Prot= np.einsum('ijk,kp->ijp',D,P.T)

    return Prot #no of angles, 3, no of points
    

def gen_points_pattern_cut(R,Nt,Np):
    import numpy.matlib as ml
 # Feed Nt as even
    Nt2= int((Nt-1)/2)
    angps= ml.repmat(np.hstack((np.ones(Nt2+1)*np.pi,np.zeros(Nt2)*np.pi)),Np,1)   
    angt = np.linspace(-np.pi/2,+np.pi/2,Nt)
    angph= np.linspace(0,Np-1,Np)*(np.pi/(Np-1))
    angphe= angps+angph[:,None]
    L=np.zeros((3,1))
    for i in range(Np):
        z= R*np.cos(np.abs(angt))
        x= R*np.sin(np.abs(angt))*np.cos(angphe[i,:])
        y= R*np.sin(np.abs(angt))*np.sin(angphe[i,:])
        L= np.hstack((L,np.vstack((x,y,z))))
    Lt= np.transpose(L)
    return Lt[1:],np.rad2deg(angt)


def comp_distance_matrix_full(L1,L2,beta):
    jc= complex(0,1)
    N1= np.shape(L1)[0]
    N2= np.shape(L2)[0]
    R12= np.zeros((N1,N2))
    M12= np.zeros((N1,N2))*np.complex(0,1)
    for i in range(N2):
        R= np.sqrt((L1[:,0]-L2[i,0])**2+(L1[:,1]-L2[i,1])**2+(L1[:,2]-L2[i,2])**2)
        R12[:,i]=R
        M12[:,i]= np.exp(jc*beta*R)/R
    return R12, M12


def gen_points_sph(DX,DY,NX,NY):

    Ro=1

    N=NX*NY
    Xe= (NX-1)*DX/2
    Ye= (NY-1)*DY/2
    x=np.linspace(-Xe,+Xe,NX)
    y=np.linspace(-Ye,+Ye,NY)
    [X,Y]= np.meshgrid(x,y)
    xl= np.reshape(X,(N,1))
    yl=np.reshape(Y,(N,1))
    
    L=np.hstack((xl,yl,np.sqrt(Ro**2-xl**2-yl**2)))
        
    return L,X,Y

def create_tridiag(d,u,l):
    N= d.size
    A= np.diag(d).astype('complex64')
    
    for i in range(N-1):
        A[0+i,1+i]=u[i] 
        A[1+i,0+i]=l[i] 

    return A