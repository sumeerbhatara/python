# -*- coding: utf-8 -*-
"""
Created on Sun Oct  1 16:26:18 2017

@author: Apu
"""

import networkx as nx
import numpy as np
import sts_matplotlib as sts_matplotlib


def create_a_path(Nx,Ny,Edge_List,En_Plot):
    """Create a path as a graph object.
    
    Keyword arguments:
    """
    
    Gsize= np.array([Ny+1,Nx+1])
    
    Nodes_Total= (Nx+1)*(Ny+1)
    Node_List= np.arange(0,Nodes_Total,1)
            
    G= nx.Graph()
    G.add_nodes_from(Node_List)
    G.add_edges_from(Edge_List)
    
    if (En_Plot==1):    
        sts_matplotlib.plot_sts_graph(G,Gsize,120)
    
    return G,Gsize


def create_a_motion(G,Node_Start,Gsize,Ndrives):
    """Create a motion where one traveres through the valid edges of a graph.
    Does not retrace and stays only on valid edges.
    
    Keyword arguments:
    """

    Node_Start=1
    
    counter=0
    
    Curr_Node_1d= Node_Start
    Prev_Node_1d= Node_Start-1

    Drive_Sequence= np.zeros(0,dtype='int')
    
    while (counter<Ndrives):        
        Next_Node=set()    
        Inx= np.unravel_index(Curr_Node_1d,Gsize)
        
        if ((Inx[0]-1)>=0):
            Next_Node.add((Inx[0]-1,Inx[1]))
        if ((Inx[0]+1)<=Gsize[0]-1):    
            Next_Node.add((Inx[0]+1,Inx[1]))
        if ((Inx[1]-1)>=0):
            Next_Node.add((Inx[0]+0,Inx[1]-1))
        if ((Inx[1]+1)<=Gsize[1]-1):
            Next_Node.add((Inx[0]+0,Inx[1]+1))
        
        Prev_Node=set()
        Pnx= np.unravel_index(Prev_Node_1d,Gsize)
        Prev_Node.add((Pnx[0],Pnx[1]))
        
        Valid_Next_Node= Next_Node.difference(Prev_Node)
        
        p=[]
            
        for k in Valid_Next_Node:
            k1d= np.ravel_multi_index(k,Gsize)
            #print(k,k1d)
            if (G.has_edge(k1d,Curr_Node_1d)):
                p.append(k1d)
        
        #print(p,len(p))
        sel_inx=np.random.randint(len(p))
        Next_Node_1d=p[sel_inx]
        
#        print(counter,Next_Node_1d)
        
        Prev_Node_1d= Curr_Node_1d
        Curr_Node_1d= Next_Node_1d

        Drive_Sequence= np.append(Drive_Sequence,Next_Node_1d)
            
        counter +=1

    
    return Drive_Sequence


def create_edge_element(DX,DY,R,Nx,Ny):
    """Create the x,y cordiantes for motion along an edge
    Keyword arguments:
    """

    Njx= np.round(2*R/(DX-2*R)*Nx).astype('int')
    Njy= np.round(2*R/(DY-2*R)*Ny).astype('int')
        
    Edge_El= np.zeros((4,2,Nx))
    Junc_El= np.zeros((4,2,Njx))
    
    x= np.linspace(R,DX-R,Nx)
    y= np.zeros(Nx)
    
    Edge_El[0,0,:]= x
    Edge_El[0,1,:]= y

    Edge_El[1,0,:]= -x
    Edge_El[1,1,:]= y
    
    y= np.linspace(R,DY-R,Ny)
    x= np.zeros(Ny)
    
    Edge_El[2,0,:]= x
    Edge_El[2,1,:]= y

    Edge_El[3,0,:]= x
    Edge_El[3,1,:]= -y

    x= np.linspace(-R,+R,Njx)
    y= np.zeros(Njx)

    Junc_El[0,0,:]= x
    Junc_El[0,1,:]= y

    Junc_El[1,0,:]= x[::-1]
    Junc_El[1,1,:]= y[::-1]

    y= np.linspace(-R,+R,Njy)
    x= np.zeros(Njy)

    Junc_El[2,0,:]= x
    Junc_El[2,1,:]= y

    Junc_El[3,0,:]= x[::-1]
    Junc_El[3,1,:]= y[::-1]
    
            
    return Edge_El,Junc_El
    
        
def create_corner_element(R,N,alpha):
    """Create the x,y cordinates for motion along a 90 degree corner
    Keyword arguments:
    """
    
    Corner_El= np.zeros((8,2,N))

    theta=np.linspace(-1,1,N)
    f= np.abs(theta)**alpha*np.sign(theta)
    angx= (f+1)/2*(np.pi/2)    

    x= R*np.cos(angx)
    y= R*np.sin(angx)

    Corner_El[0,0,:]= x
    Corner_El[0,1,:]= y

    Corner_El[1,0,:]= -x[::-1]
    Corner_El[1,1,:]= y[::-1]

    Corner_El[2,0,:]= -x
    Corner_El[2,1,:]= -y

    Corner_El[3,0,:]= x[::-1]
    Corner_El[3,1,:]= -y[::-1]

    Corner_El[4,0,:]= x[::-1]
    Corner_El[4,1,:]= y[::-1]

    Corner_El[5,0,:]= -x
    Corner_El[5,1,:]= y

    Corner_El[6,0,:]= -x[::-1]
    Corner_El[6,1,:]= -y[::-1]

    Corner_El[7,0,:]= x
    Corner_El[7,1,:]= -y
        
    return Corner_El  
    

def create_motion_equation(Drive_Sequence,Gsize,DX,DY,R,Edge_El,Junc_El,Corner_El):
    """Create the equations for motion
    
    Keyword arguments:
    """

    Inx= np.unravel_index(Drive_Sequence,Gsize)
    Iny= np.vstack((Inx[1],Inx[0])).T
    Ind=np.diff(Iny,axis=0)

    gx= np.zeros((2,0))
    
    N= Ind.shape[0]
    
    i=0
    
    while (i<N-1):
            
        # All x then y
        
        cond01a= np.all(Ind[i+0,:]==np.array([1,0]))
        cond01b= np.all(Ind[i+1,:]==np.array([0,1]))
    
            
        cond02a= np.all(Ind[i+0,:]==np.array([1,0]))
        cond02b= np.all(Ind[i+1,:]==np.array([0,-1]))
        
        cond03a= np.all(Ind[i+0,:]==np.array([-1,0]))
        cond03b= np.all(Ind[i+1,:]==np.array([0,1]))
        
        cond04a= np.all(Ind[i+0,:]==np.array([-1,0]))
        cond04b= np.all(Ind[i+1,:]==np.array([0,-1]))
        
        # All y then x
        
        cond05a= np.all(Ind[i+0,:]==np.array([0,1]))
        cond05b= np.all(Ind[i+1,:]==np.array([1,0]))
        
        cond06a= np.all(Ind[i+0,:]==np.array([0,1]))
        cond06b= np.all(Ind[i+1,:]==np.array([-1,0]))
        
        cond07a= np.all(Ind[i+0,:]==np.array([0,-1]))
        cond07b= np.all(Ind[i+1,:]==np.array([1,0]))
        
        cond08a= np.all(Ind[i+0,:]==np.array([0,-1]))
        cond08b= np.all(Ind[i+1,:]==np.array([-1,0]))
        
        # All x and then x
        
        cond09a= np.all(Ind[i+0,:]==np.array([1,0]))
        cond09b= np.all(Ind[i+1,:]==np.array([1,0]))
        
        cond10a= np.all(Ind[i+0,:]==np.array([-1,0]))
        cond10b= np.all(Ind[i+1,:]==np.array([-1,0]))
        
        # All y and then y
        
        cond11a= np.all(Ind[i+0,:]==np.array([0,1]))
        cond11b= np.all(Ind[i+1,:]==np.array([0,1]))
        
        cond12a= np.all(Ind[i+0,:]==np.array([0,-1]))
        cond12b= np.all(Ind[i+1,:]==np.array([0,-1]))
    
        if (cond01a&cond01b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[0,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([-R,+R])
            Corner_Points= Corner_Center[:,None]+Corner_El[3,:,:]        
        elif (cond02a&cond02b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[0,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([-R,-R])
            Corner_Points= Corner_Center[:,None]+Corner_El[4,:,:]
        elif (cond03a&cond03b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[1,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([+R,+R])
            Corner_Points= Corner_Center[:,None]+Corner_El[6,:,:]
        elif (cond04a&cond04b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[1,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([+R,-R])
            Corner_Points= Corner_Center[:,None]+Corner_El[1,:,:]
        elif (cond05a&cond05b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[2,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([+R,-R])
            Corner_Points= Corner_Center[:,None]+Corner_El[5,:,:]
        elif (cond06a&cond06b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[2,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([-R,-R])
            Corner_Points= Corner_Center[:,None]+Corner_El[0,:,:]
        elif (cond07a&cond07b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[3,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([+R,+R])
            Corner_Points= Corner_Center[:,None]+Corner_El[2,:,:]        
        elif (cond08a&cond08b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[3,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([-R,+R])
            Corner_Points= Corner_Center[:,None]+Corner_El[7,:,:]
        elif (cond09a&cond09b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[0,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([+0,+0])
            Corner_Points= Corner_Center[:,None]+Junc_El[0,:,:]
        elif (cond10a&cond10b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[1,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([+0,+0])
            Corner_Points= Corner_Center[:,None]+Junc_El[1,:,:]
        elif (cond11a&cond11b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[2,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([+0,+0])
            Corner_Points= Corner_Center[:,None]+Junc_El[2,:,:]
        elif (cond12a&cond12b):
            L1= Iny[i,:]*np.array([DX,DY])
            Edge_Points= L1[:,None]+Edge_El[3,:,:]
            L2= Iny[i+1,:]*np.array([DX,DY])        
            Corner_Center= L2+np.array([+0,+0])
            Corner_Points= Corner_Center[:,None]+Junc_El[3,:,:]


        g=np.hstack((Edge_Points,Corner_Points[:,1:-1]))
        gx= np.hstack((gx,g))
        i +=1

    return gx


def generate_rectilinear_motion_locations(R,N,DX,Nx,DY,Ny,alpha):

    Nxg=1
    Nyg=2
    En_Plot=0
    
    # Generate the motion path
    
#    Edge_List= np.array([[0,1],[2,3],[0,2],[1,3],[4,5],[2,4],[3,5]]) 

    Edge_List= np.array([[0,1],[2,3],[0,2],[1,3]]) 
    
    G,Gsize= create_a_path(Nxg,Nyg,Edge_List,En_Plot)
    
    # Starting Node
    
    Node_Start=1
    Ndrives= 10
        
    Drive_Sequence= create_a_motion(G,Node_Start,Gsize,Ndrives)
    
    Edge_El,Junc_El= create_edge_element(DX,DY,R,Nx,Ny)
    Corner_El= create_corner_element(R,N,alpha)
    gx= create_motion_equation(Drive_Sequence,Gsize,DX,DY,R,Edge_El,Junc_El,Corner_El)
        
    return gx


def generate_automotive_motion(gx,sheight,stilt):
    """ 
        Generate sensor motion for Drone:
        Dataformat:
        [Nframes,3,4]
        where:
            Dataformat[Nframes,xyz,location/normal/elevation/azimuth]
    """

    import sts_vector as sts_vector
    
    N= gx.shape[1]-1    
    
    Ant_Data= np.zeros((N,3,4))

    gx3d= np.zeros((N+1,3))
    
    gx3d[:,0]= gx[0,:]
    gx3d[:,2]= gx[1,:]
    gx3d[:,1]= sheight

    pAntlo= gx3d[0:-1,:]
    vMot= np.diff(gx3d,axis=0)    
    uAntno= vMot/np.linalg.norm(vMot,axis=1)[:,None]    
    uAntel= np.tile(np.array([0,1,0]),(N,1))
    uAntaz= np.cross(uAntel,uAntno)

    for i in range(N):    
        L= np.vstack((uAntno[i,:],uAntel[i,:],uAntaz[i,:]))
        Lrot= sts_vector.rotate_around_vector(uAntaz[i,:],stilt,L)
        Ant_Data[i,:,1:]= Lrot.T

    Ant_Data[:,:,0]= pAntlo

    return Ant_Data    


def generate_surveillance_motion(Nframes,AntRadius,sheight):
    """ 
        Generate sensor motion for Surveillance:
        Dataformat:
        [Nframes,3,4]
        where:
            Dataformat[Nframes,xyz,location/normal/elevation/azimuth]
    """

    dtheta= 2*np.pi/Nframes   

    angx= np.arange(0,Nframes,1)*dtheta
        
    ux= np.cos(angx)
    uz= np.sin(angx)
        
    pAntlo= np.vstack((ux*AntRadius,sheight+0*ux,uz*AntRadius)).T    
    uAntno= -np.vstack((ux,ux*0,uz)).T
    uAntel= np.tile(np.array([0,1,0]),(Nframes,1))    
    uAntaz= np.cross(uAntel,uAntno)

    Ant_Data= np.dstack((pAntlo,uAntno,uAntel,uAntaz))
    
    return Ant_Data    


def generate_motion_dictionary(R,N,DX,Nx,DY,Ny,alpha):
    
    motion_dict= {}
    
    # Generate Automotive Motion
    
    sheight=0.8
    stilt=0
    gx= generate_rectilinear_motion_locations(R,N,DX,Nx,DY,Ny,alpha)
    Ant_Data= generate_automotive_motion(gx,sheight,stilt)
    
    motion_dict['AUTOMOTIVE']= Ant_Data
    
    # Generate Drone Motion
    
    sheight= 5
    stilt=10
    gx= generate_rectilinear_motion_locations(R,N,DX,Nx,DY,Ny,alpha)
    Ant_Data= generate_automotive_motion(gx,sheight,stilt)
    
    motion_dict['DRONE']= Ant_Data
    
    # Generate surveillance Motion
    
    Nframes= 400
    AntRadius= 10
    sheight= 0.8
    
    Ant_Data= generate_surveillance_motion(Nframes,AntRadius,sheight)
    
    motion_dict['SURVEILLANCE']= Ant_Data
    
    # Generate ML Motion
    
    Nframes= 360
    AntRadius= 12
    sheight= 0.8
    
    Ant_Data= generate_surveillance_motion(Nframes,AntRadius,sheight)
    
    motion_dict['ML']= Ant_Data
    
    np.savez( "sts_motion_db.npz", **motion_dict)
    
    return            