# -*- coding: utf-8 -*-
"""
Created on Sun Oct  8 17:58:45 2017

@author: Apu
"""
import numpy as np
from pylibs import sts_vector as st
import cv2 as cv
from pylibs import sts_vector
from pylibs import sts_cad_modeling

# For dbscan clustering
#from sklearn.cluster import DBSCAN

def read_off(file):
    fo= open(file)
    fo.readline().strip().split()
    p=fo.readline().strip().split()
    n_verts, n_faces, n_dontknow = tuple([int(s) for s in p])
    verts = []
    for i_vert in range(n_verts):
        verts.append([float(s) for s in fo.readline().strip().split()])
    faces = []
    for i_face in range(n_faces):
        faces.append([int(s) for s in fo.readline().strip().split()][1:])
    fo.close
    
    v= np.asarray(verts)[:,0:3]
    f= np.asarray(faces)[:,0:3]
    
    ffilt= f-np.amin(f)
    vfilt= v[np.unique(f.flatten()),:]
            
    return vfilt,ffilt


def convert_off_to_obj(offfile,objfile,V,F,key):

    if (key==0):
        verts, faces= read_off(offfile)

    else:
        verts= V
        faces= F

    vert_obj = '\n'.join('v '+' '.join('%12.3f' %x for x in y) for y in verts)
    face_obj = '\n'.join('f '+' '.join('%d' %x for x in y) for y in (faces+1))

    f = open(objfile,'w')
    
    f.write(vert_obj)
    f.write(face_obj)
    f.close()
    
    return


def convert_mesh_to_off(offfile,verts,faces):
    
    headerlines= 'COFF\n'+str(verts.shape[0])+' '+str(faces.shape[0])+' 0\n'
    
    vert_obj = '\n'.join(' '.join('%12.5f' %x for x in y) for y in verts)
    face_obj = '\n'.join('3 '+' '.join('%d' %x for x in y) for y in faces)

    f = open(offfile,'w')
    
    f.write(headerlines)    
    f.write(vert_obj)
    f.write('\n')    
    f.write(face_obj)
    f.close()
    
    return


def remove_unrefereced_vertices(P,F):

    if (F.size!=0):
        Finx= np.sort(np.unique(F.ravel()))
        V= P[Finx]
        LUT=np.zeros(np.max(Finx)+1,dtype='int')
        pinx= np.linspace(0,Finx.size-1,Finx.size,dtype='int')
        LUT[Finx]=pinx
        R= LUT[F]
    else:
        R=np.array([])
        
    return V,R


def apply_object_healing_direct(Ver,Fac,Amin,Amax):
    """
    Uasge: Verc,Facc= apply_object_healing_direct(Ver,Fac,Amin,Amax)

    Removes all faces below Amin and above Amax area limits.
    Feed the mesh information:

    Parameters
    ----------
    Ver : float NX3
        Vertices
    Fac : int MX3
        Faces
    Amin : float (m^2)
        Min Area
    Amax : float (m^2)
        Max Area
        
    Returns
    -------
    Verc : float NX3
        Required Vertices post filtering
    Facc : int MX3
        Faces passing the filtering criterion        
    """    
    Lmat,Amat,mesh_stats= get_object_mesh_stats(Ver,Fac)
    finx=np.where((Amat>Amin)&(Amat<Amax))[0]
    Facf= Fac[finx,:]
    Verc,Facc= remove_unrefereced_vertices(Ver,Facf)

    return Verc,Facc


def get_object_mesh_stats(V,T):
    
    l1=V[T,:][:,1,:]-V[T,:][:,0,:]
    l2=V[T,:][:,0,:]-V[T,:][:,2,:]
    l3=V[T,:][:,2,:]-V[T,:][:,1,:]
    
    l1m= np.linalg.norm(l1,axis=1)
    l2m= np.linalg.norm(l2,axis=1)
    l3m= np.linalg.norm(l3,axis=1)
    
    Lmat= np.vstack((l1m,l2m,l3m)).T
    
    SideMax= np.amax(Lmat)
    SideMin= np.amin(Lmat)
    Side10P= np.percentile(Lmat,10)
    Side50P= np.percentile(Lmat,50)
    Side90P= np.percentile(Lmat,90) 
        
    area= 0.5*np.cross(l2,l1)
    amag= np.linalg.norm(area,axis=1)

    AreaMax= np.amax(amag)
    AreaMin= np.amin(amag)
    Area10P= np.percentile(amag,10)
    Area50P= np.percentile(amag,50)    
    Area90P= np.percentile(amag,90) 

    MeshStat= [SideMax,SideMin,Side10P,Side50P,Side90P,AreaMax,AreaMin,Area10P,Area50P,Area90P]
    
    return Lmat,amag,MeshStat   


def check_rt_intersection(Po,u,V):
    
    E1= V[1,:]-V[0,:]
    E2= V[2,:]-V[0,:]
    T= Po-V[0,:]
    P= np.cross(u,E2)
    Q= np.cross(T,E1)
    pe1= np.dot(P,E1)
    vsol= np.array([np.dot(Q,E2),np.dot(P,T),np.dot(Q,u)])/pe1

#   direct matrox solution
    Amat= np.vstack((-u,E1,E2))
    x= np.linalg.solve(Amat,T)    
    
    return vsol,x


def create_cylinder(a,b,c,t,r,delta):            
    key_file_write=1
#   Automeshing based on max cell size:
    Rmax= max(a,b)
    
    Nphi= np.round((2*np.pi*Rmax)/delta).astype('int')
    Nthe= np.round((2*c)/delta).astype('int')
    
    thz= np.linspace(-c,c,Nthe)
    phi= np.linspace(0,2*np.pi,Nphi)
    
    x=a*np.outer(thz*0+1,np.cos(phi))
    y=b*np.outer(thz*0+1,np.sin(phi))
    z=np.outer(thz,np.cos(phi*0))
    A=np.vstack((x[:,0:-1].flatten(),y[:,0:-1].flatten(),z[:,0:-1].flatten())).T
        
    N= Nphi-1
    
    H= np.zeros((0,3),dtype='int')
    for j in range(Nthe-1):
        G= np.zeros((0,3),dtype='int')
        F= np.array([[0,N,1],[1,N,N+1]])+j*N
        for i in range(N):
            G= np.vstack((G,F+i))
        G[-2,2]=j*N; G[-1,0]=j*N; G[-1,2]=j*N+N
        H= np.vstack((H,G))
                
    HF= remove_zeros_area_faces(A,H,1e10)

    B= A[:,np.array([0,2,1])]

    if (key_file_write==1):
        offfile='my_cylinder.off'
                        
        f = open(offfile,'w')
        
        head_txt = 'COFF\n'+str(A.shape[0])+' '+str(HF.shape[0])+' 0\n'
        vert_obj = '\n'.join(' '.join('%10.3f' %x for x in y) for y in B)
        sepr_obj = '\n'
        face_obj = '\n'.join('3 '+' '.join('%d' %x for x in y) for y in (HF))
        
        f.write(head_txt)
        f.write(vert_obj)
        f.write(sepr_obj)
        f.write(face_obj)
        f.close()
        
    return B,HF


def create_arch(a,b,delta,W,H,n,Nthe):
        
    key_file_write=1
    
    #   Automeshing based on max cell size:
    Rmax= max(a,b)
    
    Nphi= np.round((2*np.pi*Rmax)/delta).astype('int')
    
    phi= np.linspace(0,2*np.pi,Nphi)
        
    x= a*np.cos(phi)
    y= b*np.sin(phi)
    z= x*0+0    
    Lcurve= np.vstack((x,z,y)).T
    
    t= np.linspace(0,np.pi,Nthe)
    Lpath= create_superellipse(W,H,t,n)
    Ldiff=np.diff(Lpath,axis=0)
    Ldiffn= Ldiff/np.linalg.norm(Ldiff,axis=1)[:,None]
    
    theRot= np.append(0,np.rad2deg(np.arccos(np.dot(Ldiffn,np.array([0,1,0])))))
    
    Lfullc= np.zeros((0,3))
    
    for i in range(Nthe):
        Ltemp= sts_vector.rotate_around_vector(np.array([0,0,1]),theRot[i],Lcurve)+Lpath[i,:]
        Lfullc= np.vstack((Lfullc,Ltemp))
    
    A= np.copy(Lfullc)
    
    N= Nphi-1

    H= np.zeros((0,3),dtype='int')
    for j in range(Nthe+9):
        G= np.zeros((0,3),dtype='int')
        F= np.array([[0,N,1],[1,N,N+1]])+j*N
        for i in range(N):
            G= np.vstack((G,F+i))
        G[-2,2]=j*N; G[-1,0]=j*N; G[-1,2]=j*N+N
        H= np.vstack((H,G))
            
    XF= remove_zeros_area_faces(A,H,1e10)
    
    B,HF= remove_unrefereced_vertices(A,XF)
    
    B= B+np.random.randn(B.shape[0],3)*2e-3
    
    if (key_file_write==1):
        offfile='my_arch.off'
                        
        f = open(offfile,'w')
        
        head_txt = 'COFF\n'+str(B.shape[0])+' '+str(HF.shape[0])+' 0\n'
        vert_obj = '\n'.join(' '.join('%10.3f' %x for x in y) for y in B)
        sepr_obj = '\n'
        face_obj = '\n'.join('3 '+' '.join('%d' %x for x in y) for y in (HF))
        
        f.write(head_txt)
        f.write(vert_obj)
        f.write(sepr_obj)
        f.write(face_obj)
        f.close()

    return B,HF


def create_superellipse(a,b,t,n):
    
    cp= np.cos(t)
    x= a*np.sign(cp)*np.abs(cp)**(2/n)
    sp= np.sin(t)
    y= b*np.sign(sp)*np.abs(sp)**(2/n)
    z= np.zeros(t.shape)
    
    Lpath= np.vstack((x,y,z)).T

    return Lpath


def create_superellipsoid(a,b,c,t,r,delta):            
    from scipy import interpolate

    def cfun(p,q):
        cp= np.cos(p)
        f= np.sign(cp)*np.abs(cp)**q
        return f
    
    def sfun(p,q):
        sp= np.sin(p)
        f= np.sign(sp)*np.abs(sp)**q
        return f

#   Final mesh is pre-distorted
#   Code section below to sample the input data to interpolator:

    Na= 1000
    Nb= 200
    eps= 0.005
#    eps= 0.001

    key_file_write=1
    
    
    # the grid fixing
    
    R1=np.linspace(-1,-1+eps,Na)
    R2=np.linspace(-1+eps,-eps,Nb)
    R3=np.linspace(-eps,0,Na)
    R4=np.linspace(0,eps,Na)
    R5=np.linspace(eps,1-eps,Nb)
    R6=np.linspace(1-eps,1,Na)
    thex= np.hstack((R1[0:-1],R2[0:-1],R3[0:-1],R4[0:-1],R5[0:-1],R6[0:-1]))*np.pi/2
    Nthe= thex.size
    
    # phi grid fixing
    
    R1=np.linspace(-1,-1+eps,Na)
    R2=np.linspace(-1+eps,-0.5-eps,Nb)
    R3=np.linspace(-0.5-eps,-0.5,Na)    
    R4=np.linspace(-0.5,-0.5+eps,Na)
    R5=np.linspace(-0.5+eps,-eps,Nb)
    R6=np.linspace(-eps,0,Na)
    phiy= np.hstack((R1[0:-1],R2[0:-1],R3[0:-1],R4[0:-1],R5[0:-1],R6[0:-1]))
    phix= np.hstack((phiy,np.array([0]),-np.flipud(phiy)))*np.pi
    Nphi= phix.size

    Npmid= (Nphi-1)//2
    Ntmid= (Nthe-1)//2
        
    x= a*np.outer(cfun(thex,2/t),cfun(phix,2/r))
    y= b*np.outer(cfun(thex,2/t),sfun(phix,2/r))
    z= c*np.outer(sfun(thex,2/t),cfun(phix,2/r)*0+1)
    
    # Extract theta by interpolator
    
    p= np.vstack((x[:,Npmid],z[:,Npmid]))
    L= np.append(0,np.cumsum(np.linalg.norm(np.diff(p,axis=1),axis=0)))
    Np= (np.amax(L)/delta).astype('int')
    Lf= np.linspace(0,np.amax(L),Np)    
    ft = interpolate.interp1d(L,thex,kind='linear')
    the= ft(Lf)

    # Extract phi by interpolator
        
    p= np.vstack((x[Ntmid,:],y[Ntmid,:]))
    L= np.append(0,np.cumsum(np.linalg.norm(np.diff(p,axis=1),axis=0)))
    Np= (np.amax(L)/delta).astype('int')
    Lf= np.linspace(0,np.amax(L),Np)
    fp = interpolate.interp1d(L,phix,kind='linear')
    phi= fp(Lf)
    
    Nthe= the.size
    Nphi= phi.size
        
    x= a*np.outer(cfun(the,2/t),cfun(phi,2/r))
    y= b*np.outer(cfun(the,2/t),sfun(phi,2/r))
    z= c*np.outer(sfun(the,2/t),cfun(phi,2/r)*0+1)
    A=np.vstack((x[:,0:-1].flatten(),y[:,0:-1].flatten(),z[:,0:-1].flatten())).T
       
    N= Nphi-1
    
    H= np.zeros((0,3),dtype='int')
    for j in range(Nthe-1):
        G= np.zeros((0,3),dtype='int')
        F= np.array([[0,N,1],[1,N,N+1]])+j*N
        for i in range(N):
            G= np.vstack((G,F+i))
        G[-2,2]=j*N; G[-1,0]=j*N; G[-1,2]=j*N+N
        H= np.vstack((H,G))

#   Indexing is created in LHS Mode - fixed below:
                
    HF= remove_zeros_area_faces(A,H,1e8)
    B= A[:,np.array([2,1,0])]

    if (key_file_write==1):
        offfile='my_superellipsoid.off'
                        
        f = open(offfile,'w')
        
        head_txt = 'COFF\n'+str(A.shape[0])+' '+str(HF.shape[0])+' 0\n'
        vert_obj = '\n'.join(' '.join('%10.3f' %x for x in y) for y in B)
        sepr_obj = '\n'
        face_obj = '\n'.join('3 '+' '.join('%d' %x for x in y) for y in (HF))
        
        f.write(head_txt)
        f.write(vert_obj)
        f.write(sepr_obj)
        f.write(face_obj)
        f.close()
    
    return B,HF


def create_cuboid(a,b,c,delta):            

#   Automeshing based on max cell size:
    
    Nx= np.round(2*a/delta).astype('int')
    Ny= np.round(2*b/delta).astype('int')
    Nz= np.round(2*c/delta).astype('int')
    
    x= np.linspace(-a,a,Nx)
    y= np.linspace(-b,b,Ny)
    z= np.linspace(-c,c,Nz)
        
    xallx= np.hstack((x[0:-1],a+0*z[0:-1],x[::-1][0:-1],-a+0*z))
    zallx= np.hstack((-c+0*x[0:-1],z[0:-1],c+0*x[0:-1],z[::-1]))
        
    xall= xallx[0:-1]
    zall= zallx[0:-1]
    yall= np.repeat(y,xall.size)
    
    A= np.vstack((np.tile(xall,y.size),yall,np.tile(zall,y.size))).T
        
    N= xall.size
        
    H= np.zeros((0,3),dtype='int')
    for j in range(Ny-1):
        G= np.zeros((0,3),dtype='int')
        F= np.array([[0,N,1],[1,N,N+1]])+j*N
        for i in range(N):
            G= np.vstack((G,F+i))
        G[-2,2]=j*N; G[-1,0]=j*N; G[-1,2]=j*N+N
        H= np.vstack((H,G))
    
    HF= remove_zeros_area_faces(A,H,1e10)
                
#    offfile='my_cuboid.off'
#    
#    f = open(offfile,'w')
#    
#    head_txt = 'COFF\n'+str(A.shape[0])+' '+str(HF.shape[0])+' 0\n'
#    vert_obj = '\n'.join(' '.join('%10.3f' %x for x in y) for y in A)
#    sepr_obj = '\n'
#    face_obj = '\n'.join('3 '+' '.join('%d' %x for x in y) for y in (HF))
#    
#    f.write(head_txt)
#    f.write(vert_obj)
#    f.write(sepr_obj)
#    f.write(face_obj)
#    f.close()

    return A,HF


def remove_zeros_area_faces(V,T,MinMaxRatio):
    """
    Object filtering based Max/Min Ratio of areas. Retained for legacy
    super-ellipsoid calls it for removing rogue triangles.
    """     
    l1=V[T,:][:,1,:]-V[T,:][:,0,:]
    l2=V[T,:][:,0,:]-V[T,:][:,2,:]
    area= 0.5*np.cross(l2,l1)
    amag= np.linalg.norm(area,axis=1)
    thArea= np.amax(amag)/MinMaxRatio    
    inx= np.where(amag>thArea)[0]    
    TF= T[inx]
    
    return TF    


def apply_scene_filter_with_nearest_face(T,P,RS,pAnt,uAntno):
    """
    Uasge: R,V,RSF= apply_scene_filter(T,P,RS,pAnt,uAntno)

    Filters a scene for antenna looking in side + backface.

    Parameters
    ----------
    T : int NX3
        Faces
    P : float MX3
        Vertices
    RS: float (N)
        Array of Surface Impedance/face
    pAnt: float (3)
        position of the Antenna phase center
    uAntno: float (3)
        unit normal vector along the Antenna viewing side
                
    Returns
    -------
    R : int TBDX3
        faces post filtering
    V : float TBDX3
        vertices post filtering        
    """    

    G= P[T]
    C= np.mean(G,axis=1)
    
    filt_viewing_side= np.dot(C-pAnt,uAntno)>0
    
    l0= C-G[:,0,:]
    l1= C-G[:,1,:]    
    Rtxu= C-pAnt
    Rtx= Rtxu/np.linalg.norm(Rtxu,axis=1)[:,None]
    vnu= np.cross(l0,l1)
    vn= vnu/np.linalg.norm(vnu,axis=1)[:,None]
    
    surfiprod= np.sum(vn*Rtx,axis=1)
    
    filt_back_side = surfiprod<0
    
    inx_facing_surf= np.argsort(surfiprod)
    inx_max= np.where(surfiprod[inx_facing_surf]<-0.965)
    
    pAntdist= C[inx_facing_surf[inx_max],:]-pAnt
    
    Rdist= np.linalg.norm(pAntdist,axis=1)
    
    inxRmin= np.argmin(Rdist)
    
    Cnearest= C[inx_facing_surf[inxRmin]]
        
    valid_indx= np.where(filt_viewing_side&filt_back_side)[0]

    F= T[valid_indx]
    RSF= RS[valid_indx]

    V,R= remove_unrefereced_vertices(P,F)    

    return R,V,RSF,inx_facing_surf[inx_max],Cnearest


def apply_scene_filter(T,P,RS,pAnt,uAntno):
    """
    Uasge: R,V,RSF= apply_scene_filter(T,P,RS,pAnt,uAntno)

    Filters a scene for antenna looking in side + backface.

    Parameters
    ----------
    T : int NX3
        Faces
    P : float MX3
        Vertices
    RS: float (N)
        Array of Surface Impedance/face
    pAnt: float (3)
        position of the Antenna phase center
    uAntno: float (3)
        unit normal vector along the Antenna viewing side
                
    Returns
    -------
    R : int TBDX3
        faces post filtering
    V : float TBDX3
        vertices post filtering        
    """    
    
    G= P[T]
    C= np.mean(G,axis=1)
    
    filt_viewing_side= np.dot(C-pAnt,uAntno)>0

    l0= C-G[:,0,:]
    l1= C-G[:,1,:]    
    Rtx= C-pAnt
    vn= np.cross(l0,l1)
    
    filt_back_side = np.sum(vn*Rtx,axis=1)<0

    valid_indx= np.where(filt_viewing_side&filt_back_side)[0]

    F= T[valid_indx]
    RSF= RS[valid_indx]

    V,R= remove_unrefereced_vertices(P,F)    

    return R,V,RSF


def apply_scene_filter_addon_objects(P,pAnt,uAntno):
    
    filt_viewing_side= np.dot(P-pAnt,uAntno)>0

    valid_indx= np.where(filt_viewing_side)[0]

    PF= P[valid_indx]

    return PF


def PC_to_Image(P,fobj,FOOx,FOOy,resy,heightx):
    from matplotlib import cm

    bgval=1
    
    resx= resy*np.tan(np.deg2rad(FOOx))/np.tan(np.deg2rad(FOOy))
    
    res= np.round(np.array([resx,resy])).astype('int')

#    PC= np.vstack((P,fobj))
    PC= P
    
    Xextent= np.tan(np.deg2rad(FOOx))
    Yextent= np.tan(np.deg2rad(FOOy))
        
    xnu= PC[:,0]/PC[:,2]
    ynu= PC[:,1]/PC[:,2]
    
    rfilt= (np.abs(xnu)<=Xextent)&(np.abs(ynu)<=Yextent)
    
    xn= xnu[rfilt]
    yn= ynu[rfilt]
    
    depthx= PC[:,2][rfilt]
    height= heightx[rfilt]        
    heighn= (height-np.amin(height))
    cfun= 1-np.exp(-heighn)    
    
    cmapo= np.array([2,1,0])
    
    resx,resy= res[0],res[1]
    dX= 2*Xextent/(resx-1)
    dY= 2*Yextent/(resy-1)
    
    lx= (xn/dX+(resx-1)/2).astype('int')
    ly= (yn/dY+(resy-1)/2).astype('int')
    
    colx= cm.gist_earth(cfun,bytes=True)[:,cmapo]

    inx= np.argsort(depthx)[::-1]
    
    rimg= (255*bgval+np.zeros((resy,resx,3))).astype('uint8')
    rimg[ly[inx],lx[inx],:]= colx[inx,:]
                
    return np.flipud(rimg)


def convert_global_to_antenna(V,fobj,iframe,Ms,Ltx):
    
    Ps= np.vstack((V,fobj))-Ltx
    Pr= np.dot(Ps,Ms)

    return Pr

def convert_antenna_to_global(Pr,Ms,Ltx):
    
    V= np.dot(Pr,np.linalg.inv(Ms))+Ltx

    return V

    
def create_turf(N,a,b,xo,zo,alpha,turfheight,en_plot):
    
    sf= np.array([a/2,b/2])
    XY= np.random.random((N,2))*sf
    
    P= XY/sf
    
    filt= P[:,0]**alpha+P[:,1]**alpha
    
    inx= np.where(filt<=1)[0]
    
    Q= XY[inx]
    
    Q4D= np.vstack((Q*[+1,+1],Q*[-1,+1],Q*[-1,-1],Q*[+1,-1])) + np.array([xo,zo])
    
    Q4= np.hstack((Q4D,np.random.random((Q4D.shape[0],1))*turfheight))
    
    return Q4[:,[0,2,1]]


def create_lane_marking(Nseg,Npoints,turfheight,en_plot):

    zpitch= 30*12*25.4/1000
    markl= 10*12*25.4/1000
    markw= 10*25.4/1000
    markp= 3.6
    
    a= 3*markp
    b= zpitch

    markstartz= zpitch/2
    markstartx= markp
    
    sf= np.array([a,b])
    XY= np.random.random((Npoints,2))*sf-np.array([a/2,0])

    condm= (np.abs(XY[:,0])<markw/2) & (np.abs(XY[:,1]-markstartz)<markl/2)
    condl= (np.abs(XY[:,0]-markstartx)<markw/2) & (np.abs(XY[:,1]-markstartz)<markl/2)
    condr= (np.abs(XY[:,0]+markstartx)<markw/2) & (np.abs(XY[:,1]-markstartz)<markl/2)
            
    filt= (condl|condr)|condm
    
#    inx= np.where(np.logical_not(filt))[0]
    inx= np.where(filt)[0]
    
    Q4D= np.zeros((0,2))
    
    for i in range(Nseg):
        Q4D= np.vstack((Q4D,XY[inx]+np.array([0,zpitch*i])))
        
    Q4= np.hstack((Q4D,np.random.random((Q4D.shape[0],1))*turfheight))
    
    return Q4[:,[0,2,1]]

def create_park_block(N,a,b,xo,zo,R,turfheight,en_plot):
    
    sf= np.array([a/2,b/2])
    XY= np.random.random((N,2))*sf
    
    xyr= XY-1*np.array([a/2-R,b/2-R])
    
    cond1= (xyr[:,0]**2+xyr[:,1]**2)>R**2
    cond2= (xyr[:,0]>0)&(xyr[:,1]>0)
    
    filt= cond1&cond2
    
    inx= np.where(np.logical_not(filt))[0]
    
    Q= XY[inx]
    
    Q4D= np.vstack((Q*[+1,+1],Q*[-1,+1],Q*[-1,-1],Q*[+1,-1])) + np.array([xo,zo])
    
    Q4= np.hstack((Q4D,np.random.random((Q4D.shape[0],1))*turfheight+0.01))
    
    return Q4[:,[0,2,1]]


def create_ellipsoidal_turf(N,a,b,alpha,zo,turfheight,en_plot):
    
    sf= np.array([a/2,b/2])
    XY= np.random.random((N,2))*sf
    
    P= XY/sf
    
    filt= P[:,0]**alpha+P[:,1]**alpha
    
    inx= np.where(filt<=1)[0]
    
    Q= XY[inx]
    
    Q4D= np.vstack((Q*[+1,+1],Q*[-1,+1],Q*[-1,-1],Q*[+1,-1])) + np.array([0,b/2+zo])
    
    Q4= np.hstack((Q4D,np.random.random((Q4D.shape[0],1))*turfheight))
    
    return Q4[:,[0,2,1]]


def convert_scene_to_images(fpath,keyx,Nframes,motion_dict,scene_dict,resy,en_plots):    
    import time
    import cv2 as cv
    import os
    
    font_size= 1.2
    font = cv.FONT_HERSHEY_SIMPLEX
    font_color_camera= (0,165,255)

    
    FOOx= 25.47
    FOOy= 15
   
    folder= fpath+keyx+'/'
    
    M= motion_dict[keyx]
    D= scene_dict['SCENE_'+keyx]
    
    P=  D[0]
    F=  D[1]
    RS= D[2]

    if (keyx=='SURVEILLANCE'):        
        N=5000
        a= 3
        b=3
        alpha=1.2
        xo=0
        zo=0
        sheight=0.1
        en_plot=1
        
        fobj= create_turf(N,a,b,xo,zo,alpha,sheight,en_plot)
    else:
        N,a,b,xo,zo,R,turfheight,en_plot=400000,156,156,85,85,10,0.15,1        
        fobj= create_park_block(N,a,b,xo,zo,R,turfheight,en_plot)
                
    iframe=0
    
    while(iframe<Nframes):    

        Ms= M[iframe,:,:]
        Ltx= Ms[:,0]        
        uAntno= Ms[:,1]
        
        Rfilt,Vfilt,RSF= apply_scene_filter(F,P,RS,Ltx,uAntno)

        fobjf= apply_scene_filter_addon_objects(fobj,Ltx,uAntno)
                
        Pr= convert_global_to_antenna(Vfilt,fobjf,iframe,Ms[:,np.array([3,2,1])],Ltx)
                
        Vglobal= convert_antenna_to_global(Pr,Ms[:,np.array([3,2,1])],Ltx)

        heightx= Vglobal[:,1]
        
        rimg= PC_to_Image(Pr,fobjf,FOOx,FOOy,resy,heightx)
        
        dimg= cv.resize(rimg,None,fx=0.5,fy=0.5,interpolation=cv.INTER_LANCZOS4)
#        fimg= np.fliplr(dimg).copy()
        fimg= dimg.copy()

        cv.putText(fimg,keyx+': #'+format(iframe,'03d'),(20,50), font, font_size,font_color_camera,2,cv.LINE_AA) 

        if (en_plots==1):
            cv.imshow(keyx,fimg)

        cv.imwrite(folder+'scene_'+str(iframe+100)+'.png',fimg)

        print('Done dumping '+keyx+' Frame: '+str(np.round(iframe/(Nframes-1)*100,2)),'% completed')        
        
        if cv.waitKey(1) & 0xFF == ord('q'): break
        time.sleep(0.05)    
        iframe +=1

    return


def convert_object_to_images(fpath,obj_dict,resy,en_plots):    
    import time
    import cv2 as cv

    font_size= 1.2
    font = cv.FONT_HERSHEY_SIMPLEX
    font_color_camera= (0,165,255)
    
    FOOy= 10
    FOOx= np.rad2deg(np.arctan((np.tan(np.deg2rad(FOOy))/720)*1280))
    
#    theta_looking= 0
       
    Nseg=8
    Npoints= 100000
    turfheight=0.1
    en_plot=0
    
    fobj= create_lane_marking(Nseg,Npoints,turfheight,en_plot)
        
    for p in obj_dict.keys():
        xloc=1.8*(np.random.randint(2)*2-1)
        P=  obj_dict[p][0]+np.array([xloc,0,20])
        F=  obj_dict[p][1]
        RS= obj_dict[p][2]*np.ones(F.shape[0])

##
        Ltx= np.array([1,0.8,0])
        uAntno= np.array([0,0,1])
        
        Rfilt,Vfilt,RSF= apply_scene_filter(F,P,RS,Ltx,uAntno)                
        Pr= convert_global_to_antenna(Vfilt,fobj,0,np.eye(3),Ltx)
                
        Vglobal= convert_antenna_to_global(Pr,np.eye(3),Ltx)

        heightx= Vglobal[:,1]
        
        rimg= PC_to_Image(Pr,fobj,FOOx,FOOy,resy,heightx)
        
        dimg= cv.resize(rimg,None,fx=0.5,fy=0.5,interpolation=cv.INTER_LANCZOS4)
        fimg= np.fliplr(dimg).copy()
        cv.putText(fimg,p,(20,50), font, font_size,font_color_camera,2,cv.LINE_AA) 

        if (en_plots==1):
            cv.imshow(p,fimg)

        cv.imwrite(fpath+p+'.png',fimg)

        print('Done dumping '+p)        
    
        if cv.waitKey(1) & 0xFF == ord('q'): break
        time.sleep(0.05)    

    return

def convert_object_to_images_endiya(V,F,resy,en_plots):    

    keyx=' '

    font_size= 1.2
    font = cv.FONT_HERSHEY_SIMPLEX
    font_color_camera= (0,165,255)
    
    FOOy= 10
    FOOx= np.rad2deg(np.arctan((np.tan(np.deg2rad(FOOy))/720)*1280))
    
#    theta_looking= 0
       
    Nseg=8
    Npoints= 10000
    turfheight=0.1
    en_plot=0
    
    fobj= create_lane_marking(Nseg,Npoints,turfheight,en_plot)
        

    xloc=1.8*(np.random.randint(2)*2-1)
    P=  V+np.array([0,0,10])*1
#    F=  obj_dict[keyx][1]
    RS= 1*np.ones(F.shape[0])

##
    Ltx= np.array([0,0.8,0])
    uAntno= np.array([0,0,1])
    
    Rfilt,Vfilt,RSF= apply_scene_filter(F,P,RS,Ltx,uAntno)                
    Pr= convert_global_to_antenna(Vfilt,fobj[0:10,:],0,np.eye(3),Ltx)
            
    Vglobal= convert_antenna_to_global(Pr,np.eye(3),Ltx)

    heightx= Vglobal[:,1]
    
    rimg= PC_to_Image(Pr,fobj,FOOx,FOOy,resy,heightx)
    
    dimg= cv.resize(rimg,None,fx=0.5,fy=0.5,interpolation=cv.INTER_LANCZOS4)
    fimg= np.fliplr(dimg).copy()
    cv.putText(fimg,keyx,(20,50), font, font_size,font_color_camera,2,cv.LINE_AA) 

    print('Done dumping '+keyx)        
    

    return fimg


def convert_to_antenna_view(V,M,iframe):
    
    Ms= M[iframe,:,:]
    Ltx= Ms[:,0]        
    PL= convert_global_to_antenna_simple(V,iframe,Ms[:,np.array([3,2,1])],Ltx)

    return PL

def convert_global_to_antenna_simple(V,iframe,Ms,Ltx):
    
    Ps= V-Ltx
    Pr= np.dot(Ps,Ms)

    return Pr

def generate_object_data_general(V,T,angx,R):
            
    U= st.get_rotated_point_set(V,np.array([0,angx,0]),np.array([0,0,R]))
    
    C= np.mean(U[T],axis=1)
    
    Rlist= np.linalg.norm(C,axis=1)
    
    inx= np.argmin(Rlist)
    
    Cmin= C[inx,:]
        
    dZ= R/Rlist[inx]*Cmin[2]-Cmin[2]
    
    P= U+np.array([0,0,dZ])

    NPc= np.array([0,P.shape[0]])
    NFc= np.array([0,T.shape[0]])

    return P,T,NPc,NFc


def generate_object_data(params,delta,R):
    
    a= params[0] # axis
    b= params[1] # axis
    c= params[2] # axis
    r= params[3] # shape
    t= params[4] # shape
    x= params[5] # rotation along y
        
    V,T= create_superellipsoid(a,b,c,t,r,delta)
    
    W= V+np.array([0,0,-np.amin(V[:,2])+R])
    
    U= st.get_rotated_point_set(W,np.array([0,x,0]),np.array([0,0,0]))

    NPc= np.array([0,W.shape[0]])
    NFc= np.array([0,T.shape[0]])

    return U,T,NPc,NFc


def break_pointCloud(D,dist):
    import numpy as np
    import scipy.cluster.hierarchy as hac

    z = hac.linkage(D,method='complete')
#    knee = np.diff(z[::-1, 2], 2); knee[knee.argmax()] = 0; num_clust= knee.argmax() + 2
#    parts= hac.fcluster(z,num_clust,'maxclust')
    parts= hac.fcluster(z,dist,criterion='distance')

    PC= np.zeros((0,D.shape[1])); NP= np.array([0])

    for i in range(parts.max()):
        p= D[np.where(parts==i+1)[0]]
        PC= np.vstack((PC,p))
        NP= np.hstack((NP,p.shape[0]))
   
    return PC,np.cumsum(NP),parts.max(),parts


def convert_pc_to_fv_turbo(Self_Loc,sts_vars,F,P,ResS,iframe):

    uAntno= np.array([0,0,1])
    resy= 720
    keyx='camera: '
    
    font_size= 1.2
    font = cv.FONT_HERSHEY_SIMPLEX
    font_color_camera= (0,165,255)
                    
    Rfilt,Vfilt,RSF= apply_scene_filter(F,P,ResS,Self_Loc,uAntno)
    
    fobj= np.zeros((0,3))
            
    Pr= Vfilt-Self_Loc
    
    heightx= Vfilt[:,1]+0.8
            
    rimg= PC_to_Image(Pr,fobj,sts_vars['FOVx'],sts_vars['FOVy'],resy,heightx)
    dimg= cv.resize(rimg,None,fx=0.5,fy=0.5,interpolation=cv.INTER_LANCZOS4)
    #        fimg= np.fliplr(dimg).copy()
    fimg= dimg.copy()
    cv.putText(fimg,keyx+': #'+format(iframe,'03d'),(20,50), font, font_size,font_color_camera,2,cv.LINE_AA) 

    return fimg

def create_tunnel():
    
    # tunnel parameters
    # H= inner height clearance
    # W= inner side clearance
    # T = thickness of the concrete
    # L= length of the tunnel
    
    h= 4.9
    w= 2*3.7+2*1.0
    t= 1
    l= 10
    
    # Define points
    
    V=[]
    
    V.append(np.array([w/2,0,0]))
    V.append(np.array([w/2+t,0,0]))
    V.append(np.array([w/2+t,h+t,0]))
    V.append(np.array([w/2,h,0]))
    V.append(np.array([-w/2,0,0]))
    V.append(np.array([-w/2-t,0,0]))
    V.append(np.array([-w/2-t,h+t,0]))
    V.append(np.array([-w/2,h,0]))
    
    V.append(np.array([w/2,0,l]))
    V.append(np.array([w/2+t,0,l]))
    V.append(np.array([w/2+t,h+t,l]))
    V.append(np.array([w/2,h,l]))
    V.append(np.array([-w/2,0,l]))
    V.append(np.array([-w/2-t,0,l]))
    V.append(np.array([-w/2-t,h+t,l]))
    V.append(np.array([-w/2,h,l]))
    
    # Define faces
    
    F= []
    
    F.append(np.array([8,0,1,2,6,5,4,7,3]))
    F.append(np.array([8,14,10,9,8,11,15,12,13]))
    F.append(np.array([4,1,9,10,2]))
    F.append(np.array([4,6,14,13,5]))
    F.append(np.array([4,6,2,10,14]))
    F.append(np.array([4,3,11,8,0]))
    F.append(np.array([4,4,12,15,7]))
    F.append(np.array([4,3,7,15,11]))
    
    
    Nv= len(V)
    Nf= len(F)
    
    strx= 'COFF\n'+str(Nv)+' '+str(Nf)+' 0'+'\n'
    
    for i in range(Nv):
        strx= strx+' '.join(V[i].astype('str'))+'\n'
    
    for i in range(Nf):
        strx= strx+' '.join(F[i].astype('str'))+'\n'
    
    f = open('tunnel.off','w')
    f.write(strx)
    f.close()

    return
