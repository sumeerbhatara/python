# -*- coding: utf-8 -*-
"""
Created on Fri Dec  8 21:20:07 2017

@author: Apu
"""

import numpy as np
from pylibs import sts_vector
import matplotlib.pyplot as plt
from pylibs import sts_matplotlib

def create_ms_90deg_bend(loc_sta,loc_end,Np,w):
    
    a= np.abs(loc_end[0]-loc_sta[0])
    b= np.abs(loc_end[1]-loc_sta[1])
    
    ellip_center= []
    ellip_center.append(np.array([loc_sta[0],loc_end[1],0]))
    ellip_center.append(np.array([loc_end[0],loc_sta[1],0]))
    
    theta= np.linspace(0,np.pi/2,Np)
    
    x= -a*np.cos(theta)
    y= -b*np.sin(theta)
    
    Lpath= np.zeros((x.shape[0],3))
    Lpath[:,0]=x
    Lpath[:,1]=y
    
    Lpath=ellip_center[0]+Lpath
    
    Lcurve=np.array([[-w/2,0,0],[w/2,0,0]])
        
    colx,symx= sts_matplotlib.set_good_colors_markers()
        
    Nthe= Lpath.shape[0]
    
    Ldiff=np.diff(Lpath,axis=0)
    Ldiffn= Ldiff/np.linalg.norm(Ldiff,axis=1)[:,None]
    
    rotAngle=np.rad2deg(np.arccos(np.dot(Ldiffn,np.array([0,1,0]))))
    theRot= np.append(180,rotAngle)
    theRot[-1]=90
    
    Lfullc= np.zeros((0,3))
    
    for i in range(Nthe):
        Ltemp= sts_vector.rotate_around_vector(np.array([0,0,1]),-theRot[i],Lcurve)+Lpath[i,:]    
        Lfullc= np.vstack((Lfullc,Ltemp))
    
    
    p1=Lfullc[0::2,:]
    p2=Lfullc[1::2,:]
    
    Lfullf= np.vstack((p1,p2[::-1],p1[0,:]))
    
    plt.figure(1)
    for j in range(1):
        plt.plot(Lcurve[:,0],Lcurve[:,1],'rs')
        plt.plot(Lpath[:,0],Lpath[:,1],c=colx[j],lw=2,alpha=0.2)
        plt.plot(Lfullf[:,0],Lfullf[:,1],'.-')
        plt.axis('equal')
    #plt.axis([156.4292-30,156.4292+30,-145.95127-30,-145.95127+30]);    
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid('on')

    return Lfullf


def create_rectangle(W,L,loc):
    
    x=np.array([-W/2,W/2,W/2,-W/2,-W/2])+loc[0]
    y=np.array([-L/2,-L/2,L/2,L/2,-L/2])+loc[1]
    
    L= np.vstack((x,y)).T
        
    return L


def dump_path_to_gdstext(fname,polyg,flipx,shifx):

    header='HEADER 600 \nBGNLIB 3/12/2018 13:23:52 3/12/2018 13:23:52 \nLIBNAME LIB \nUNITS 1 1e-006 \nBGNSTR 3/12/2018 13:23:52 3/12/2018 13:23:52 \nSTRNAME PCB \n'
    plybody= '\nBOUNDARY \nLAYER 5 \nDATATYPE 0 \nXY \n' 
    tailx='ENDSTR \nENDLIB'

    Nseg= len(polyg)
    
    bodyy=''
    
    for i in range(Nseg):              
        polyx=polyg[i]        
        Ncur= len(polyx)        
        for j in range(Ncur):
            bodyx=plybody                      
            pol= polyx[j]
            Np= pol.shape[0]
            xyc= pol*flipx[i]+shifx[i]
            recti= xyc.astype('int')
            print(pol,pol.shape,Np)
            for k in range(Np):
                bodyx= bodyx+str(recti[k,0])+': '+str(recti[k,1])+'\n'
            bodyx= bodyx+'ENDEL\n'
            bodyy= bodyy+bodyx
        
    full_string= header+bodyy+tailx
    
    f = open(fname,"w")
    f.write(full_string)
    f.close()

    return


def load_kicad_mod(fname):
    import re
    
    with open(fname) as myfile:
        container = myfile.read()
    
    content= re.sub('[ \t]+', ' ',container)
    
    d=find_matching_parenthesis(content)    

    # extract poly
        
    q=list(find_all(content,'fp_poly'))
    
    N= len(q)

    Lctot=[]
    
    for i in range(N):
        Lcx=[]
        Lcy=[]
        g=content[q[i]-1:d[q[i]-1]]
        h=re.sub('\)','',re.sub('\(','',re.sub('pts','',g[8:])))
        g= h.split('xy')
        Ng= len(g)
        for i in range(1,Ng,1):
            gs= g[i].split()
            Lcx.append(float(gs[0]))
            Lcy.append(float(gs[1]))
        Lcnp= np.vstack((np.array(Lcx),np.array(Lcy))).T
        Lctot.append(Lcnp)

    # extract pads

    q= list(find_all(content,'pad'))
    
    Npads=len(q)
    
    padname=[]
    padxy= np.zeros((Npads,2))
    padsi= np.zeros((Npads,2))
    
    for i in range(Npads):
        padline= re.sub('\)','',re.sub('\(','',content[q[i]:d[q[i]-1]]))
        padsplit= padline.split()
        padname.append(padsplit[1])
        padxy[i,0]= np.float(padsplit[5])
        padxy[i,1]= np.float(padsplit[6])
        
        try:
            padsi[i,0]= np.float(padsplit[8])
            padsi[i,1]= np.float(padsplit[9])
            print('normal execution')
        except:
            print('exception') 
            padsi[i,0]= np.float(padsplit[9])
            padsi[i,1]= np.float(padsplit[10])
        
    return Lctot,N,padname,padxy,padsi,Npads


def show_kicad_mod(Lctot,N,padname,padxy,padsi,Npads,pno):

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    plt.figure(pno)
    for j in range(N):
        plt.plot(Lctot[j][:,0],Lctot[j][:,1],c=colx[j],lw=1,alpha=0.7)
    for j in range(Npads):
        plt.plot(padxy[j,0],padxy[j,1],markerfacecoloralt=colx[j],marker='s',alpha=0.7)
        
    plt.axis('equal')
    #plt.axis([156.4292-30,156.4292+30,-145.95127-30,-145.95127+30]);    
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid(True)

    return


def load_kicad_mod_retired(fname):
    import re
    
    with open(fname) as myfile:
        container = myfile.read()
    
    content= re.sub('[ \t]+', ' ',container)
    
    d=find_matching_parenthesis(content)    
        
    q=list(find_all(content,'fp_poly'))
    
    N= len(q)

    Lctot=[]
    
    for i in range(N):
        Lcx=[]
        Lcy=[]
        g=content[q[i]-1:d[q[i]-1]]
        h=re.sub('\)','',re.sub('\(','',re.sub('pts','',g[8:])))
        g= h.split('xy')
        Ng= len(g)
        for i in range(1,Ng,1):
            gs= g[i].split()
            Lcx.append(float(gs[0]))
            Lcy.append(float(gs[1]))
        Lcnp= np.vstack((np.array(Lcx),np.array(Lcy))).T
        Lctot.append(Lcnp)
    
    return Lctot,N
    
    
def find_matching_parenthesis(text):
    
    istart = []  # stack of indices of opening parentheses
    d = {}
    
    for i, c in enumerate(text):
        if c == '(':
             istart.append(i)
        if c == ')':
            try:
                d[istart.pop()] = i
            except IndexError:
                print('Too many closing parentheses')
    if istart:  # check if stack is empty afterwards
        print('Too many opening parentheses')

    return d


def find_all(a_str, sub):
    start = 0
    while True:
        start = a_str.find(sub, start)
        if start == -1: return
        yield start
        start += len(sub) # use start += 1 to find overlapping matches


def parse_gds(fname):
    import re
    
    with open(fname) as myfile:
        container = myfile.read()
    
    content= re.sub('[ \t]+', ' ',container)
        
    p=[line for line in content.split('\n') if line.strip() != '']
    
    q=[re.sub( '\s+', ' ',line).strip() for line in p]
    
    N= len(q)
    
    g1=[]
    g2=[]
    
    for inx in range(N):        
        if ('XY' in q[inx]):
            g1.append(inx)
        if ('ENDEL' in q[inx]):
            g2.append(inx)
            
    M= len(g1)
    
    fullvert=[]
    
    for inx in range(M):
        r= q[g1[inx]:g2[inx]]        
        Nseg= len(r)    
        patvertex= np.zeros((Nseg,2))
        for j in range(Nseg):
            pat= r[j]
            s= re.sub( ':', ' ',pat)
            pat= re.sub( 'XY', '',s)        
            #print(inx,j,pat)
            pats= pat.split()
            patvertex[j,0]= float(pats[0])
            patvertex[j,1]= float(pats[1])
    
        fullvert.append(patvertex)

    return fullvert


def rotate_gds(Pol,theta):
    
    Polr= []
    
    N= len(Pol)
    
    thetar= np.deg2rad(theta)
    
    A= np.array([[np.cos(thetar),np.sin(thetar)],[-np.sin(thetar),np.cos(thetar)]])
    
    for i in range(N):        
        P= Pol[i]        
        temp= np.dot(P,A)        
        Polr.append(temp)
        
    return Polr

    
def show_gds(Pol,um2mm,plot_no):

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    N= len(Pol)

    plt.figure(plot_no)        
    for i in range(N):
        Pols= Pol[i]*um2mm  
        plt.plot(Pols[:,0],Pols[:,1],c=colx[np.mod(i,100)],lw=2,alpha=1.0)
    plt.axis('equal')
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid(True)

    return


def show_text(texts,loc,plot_no):
    
    N= len(texts)

    plt.figure(plot_no)

    valist= (N//2)*[ 'top','bottom']        

    for i in range(N):
        plt.text(loc[i,0],loc[i,1],texts[i],ha='center',va= valist[i],size=10,rotation=0)
            
    plt.axis('equal')
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid(True)

    return


def scale_gds(Pol,um2mm,key,plot_no):

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    N= len(Pol)
    
    antpol= []

    for i in range(N):
        Pols= Pol[i]*um2mm
        antpol.append(Pols)
        
    if (key==1):    
        plt.figure(plot_no)        
        for i in range(N):
            Pols= antpol[i]
            plt.plot(Pols[:,0],Pols[:,1],c=colx[np.mod(i,100)],lw=2,alpha=0.5)
        plt.axis('equal')
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid(True)
    

    return antpol


def show_rfic(Nic,IC_yref,ic_xpitch,plot_no):

    ICx= 6.5
    ICy= 4.5
    ICp= np.array([ic_xpitch,0])
    ICloc= np.array([-(Nic-1)*ICp[0]/2,IC_yref])
                 
    IC= np.array([[-ICx/2,-ICy/2],[+ICx/2,-ICy/2],[+ICx/2,+ICy/2],[-ICx/2,+ICy/2],[-ICx/2,-ICy/2]])
    
    plt.figure(plot_no)    

    ic_poly=[]
    for i in range(Nic):
        ICx= (IC+ICloc+ICp*i)
        ic_poly.append(ICx)
        plt.fill(ICx[:,0],ICx[:,1],lw=1,c='tab:brown',alpha=0.8)

    return ic_poly


def parse_gds_beta(fname):
    import re

    with open(fname) as myfile:
        container = myfile.read()
    
    content= re.sub('[ \t]+', ' ',container)
        
    p=[line for line in content.split('\n') if line.strip() != '']
    
    q=[re.sub( '\s+', ' ',line).strip() for line in p]
    
    N= len(q)
    
    g1=[]
    g2=[]
    
    for inx in range(N):        
        if ('XY' in q[inx]):
            g1.append(inx)
        if ('ENDEL' in q[inx]):
            g2.append(inx)
            
    M= len(g1)
    
    fullvert=[]
    layername=[]
    
    for inx in range(M):
        r= q[g1[inx]:g2[inx]]        
        Nseg= len(r)    
        patvertex= np.zeros((Nseg,2))
        layerinfo= q[g1[inx]-2:g1[inx]]
        layerno= np.int(layerinfo[0].strip().split()[1])
        layername.append(layerno)
        
        for j in range(Nseg):
            pat= r[j]
            s= re.sub( ':', ' ',pat)
            pat= re.sub( 'XY', '',s)        
            #print(inx,j,pat)
            pats= pat.strip().split()
            #print(pats)
            patvertex[j,0]= float(pats[0])*1e-3
            patvertex[j,1]= float(pats[1])*1e-3
    
        fullvert.append(patvertex)

    return fullvert,layername


def create_unit_arc(Nseg,sta,theta):
    
    td= np.linspace(sta,sta+np.deg2rad(theta),Nseg)
    uR= np.vstack((np.cos(td),np.sin(td))).T
    
    return uR
    

def create_one_circular_path(Nseg,ta,tb,tx,xloc,w,deltaR):

    Rnom= (xloc+w/2)
    dR= deltaR[0]            
    s1= tapering_radius_curve(Nseg,ta,tb,tx,Rnom,dR)

    Rnom= (xloc-w/2)
    dR= deltaR[1]            
    s2= tapering_radius_curve(Nseg,ta,tb,tx,Rnom,dR)
    
    Lp= np.vstack((s1,np.flipud(s2)))
    Lq= np.vstack((Lp,Lp[0,:]))

    return Lq


def create_pad(ploc,pnos):

    pad_string= '(pad '+pnos+' smd rect (at '+str(ploc[0])+' '+str(ploc[1])+' 90 ) (size 0.05 0.05) (layers F.Cu F.Mask))\n'
    
    return  pad_string


def create_points_to_msklist(Lq):    
    point_start= '(fp_poly (pts '
    A=['(xy '+np.array_str(Lq[inx,:],suppress_small=1)[1:-1]+') ' for inx in range(Lq.shape[0])]
    B= point_start+''.join(A)+') (layer F.Cu) (width 0.0002))\n\n'

    return B


def create_points_to_msklist_turbo(Lq,flip_vec):    
    point_start= '(fp_poly (pts '
    A=['(xy '+np.array_str(Lq[inx,:]*flip_vec,suppress_small=1)[1:-1]+') ' for inx in range(Lq.shape[0])]
    B= point_start+''.join(A)+') (layer F.Cu) (width 0.0002))\n\n'

    return B


def tapering_radius_curve(Nseg,ta,tb,tx,Rnom,dR):
    
    Nseg=201

    theta= np.linspace(ta,tb,Nseg)
    N= theta.size
    C= np.zeros(N)
    
    for i in range(N):
        t= theta[i]
        if ((t<(ta+tx))&(t>=ta)):
            tval= ((t-ta)/tx-0.5)*np.pi
            f1= (1-np.sin(tval))/2
            C[i]= Rnom-dR+dR*f1
        elif ((t>=(ta+tx))&(t<=(tb-tx))):
            C[i]=Rnom-dR
        elif ((t>(tb-tx))&(t<=tb)):
            tval= ((t-tb)/tx-0.5)*np.pi
            f1= (1-np.sin(tval))/2
            C[i]= Rnom-dR+dR*f1

    uR= C[:,None]*np.vstack((np.cos(theta),np.sin(theta))).T

    return uR

def create_tx_system_bends(modname,pad_names_sta,pad_names_end,Npb,Nps,bs,pad_stax,pad_endx,tra_wid,flip_key):

    if (flip_key==0): 
        pad_sta= pad_stax*np.array([+1,+1])
        pad_end= pad_endx*np.array([+1,+1])
    elif (flip_key==1):        
        pad_sta= pad_stax*np.array([-1,+1])
        pad_end= pad_endx*np.array([-1,+1])
            
    R= bs/np.sin(np.deg2rad(22.5))
    
    pad_tot= np.vstack((pad_sta,pad_end))
    
    # starting bend
    
    angt= np.deg2rad(np.linspace(0,45,Npb))
    
    Cloc= pad_sta[1,:]+np.array([R,0])
    d1= R*np.exp(1j*angt)
    Lsta= Cloc[None,:]-np.vstack((d1.real,d1.imag)).T
    
    # ending bend
    
    Cloc= pad_end[1,:]+np.array([0,R])
    d1= R*np.exp(1j*angt)
    Lend= Cloc[None,:]-np.vstack((d1.imag,d1.real)).T
    
    Lend=np.flipud(Lend)
    
    # in between section
    
    L1= Lsta[-1,:]
    L2= Lend[+0,:]
    
    distx= np.linspace(0,np.linalg.norm(L2-L1),Nps)
    uc= np.exp(1j*np.pi/4).conj()
    uv= np.array([uc.real,uc.imag])
    Lstr= L1+np.outer(distx,uv)[1:-1,:]
    
    # Create the curve cordinates
    
    Lcurve2= np.zeros((0,2))
    for i in range(tra_wid.size):
        p1=np.array([-tra_wid[i]/2,0]) + pad_sta[i,:]
        p2=np.array([+tra_wid[i]/2,0]) + pad_sta[i,:]
        Lcurve2= np.vstack((Lcurve2,p1,p2))
    
    Lcurve= np.zeros((Lcurve2.shape[0],3))
    
    Lcurve[:,0:2]= np.copy(Lcurve2)
    
    Lcurve= Lcurve-np.mean(Lcurve,axis=0)
        
    # Sweep Lcurve on Lsweep    
    
    Lpath2= np.vstack((Lsta,Lstr,Lend))
    Lpath= np.zeros((Lpath2.shape[0],3))
    Lpath[:,0:2]= np.copy(Lpath2)
      
    
    Nthe= Lpath.shape[0]
    
    Ldiff=np.diff(Lpath,axis=0)
    Ldiffn= Ldiff/np.linalg.norm(Ldiff,axis=1)[:,None]
    
    theRot= np.append(180,np.rad2deg(np.arccos(np.dot(Ldiffn,np.array([0,1,0])))))
    theRot[-1]=90
    
    Lfullc= np.zeros((0,3))
    
    for i in range(Nthe):
        Ltemp= sts_vector.rotate_around_vector(np.array([0,0,1]),-theRot[i],Lcurve)+Lpath[i,:]    
        Lfullc= np.vstack((Lfullc,Ltemp))
    
    # Split the data per curve
    
    Ntur=3
    
    Cpoly= ''
    Lp= np.zeros((0,2))
    Lpointset=[]
    
    for i in range(Ntur):
        inx= 2*i    
        trackf= Lfullc[inx+0::6,0:2]
        trackb= Lfullc[inx+1::6,0:2]
        L1= np.vstack((trackf,np.flipud(trackb)))
        L2= np.vstack((L1,trackf[0,:]))
        print(i,L1.shape,L2.shape)

        if (flip_key==0): 
            Lf= L2*np.array([+1,+1])
        elif (flip_key==1):        
            Lf= L2*np.array([-1,+1])
            
        C= create_points_to_msklist(Lf)        
        Cpoly = Cpoly+C
    
        Lp= np.vstack((Lp,Lf))
        Lpointset.append(Lf)
    
    
    #####################################
    # Create the header
    #####################################
    
    header='(module '+modname+' (layer F.Cu) (tedit 5A269AB6) \
      (fp_text reference TXA3 (at 0 1.2 90) (layer F.SilkS) \
        (effects (font (size 0.4 0.4) (thickness 0.1))) \
      ) \
      (fp_text value TX_ANT_2X2 (at -2.2 3 90) (layer F.SilkS) \
        (effects (font (size 0.5 0.5) (thickness 0.125))) \
      )\
    \n'
    
    
    #####################################
    # Create the pins
    #####################################
    
    padl_all= np.vstack((pad_sta,pad_end))
    padn_all= pad_names_sta+pad_names_end
    
    Pstri= ''
    for i in range(len(padn_all)):
        C= create_pad(padl_all[i,:],padn_all[i])
        Pstri=Pstri+C
    
    Tot_string= header+Cpoly+Pstri+')'
    
    fname= modname+'.kicad_mod'
    f = open(fname,"w")
    f.write(Tot_string)
    f.close()

    return Lpointset,pad_tot


def create_straight_path_function(x,pad_sta,pad_end,Npb,pad_ext):
        
    T= 2*(pad_end[0]-pad_sta[0])+4*pad_ext
    yn= np.sign(pad_end[1]-pad_sta[1])*np.cos(2*np.pi/T*(x-(pad_sta[0]-pad_ext)))
    ymean= (pad_end[1]+pad_sta[1])/2
    yswin= (pad_end[1]-pad_sta[1])/2
    
    if (x<=pad_sta[0])&(x>(pad_sta[0]-pad_ext)):
        y= pad_sta[1]
    elif (x>=(pad_end[0]+pad_ext))&(x<=(pad_sta[0]-pad_ext)):
        yn= -np.cos(2*np.pi/T*(x-(pad_sta[0]-pad_ext)))
        y= yswin*yn+ymean
    elif (x>=pad_end[0])&(x<(pad_end[0]+pad_ext)):
        y= pad_end[1]

    return y   


def create_rx_system_bends(modname,pad_names_sta,pad_names_end,Npb,pad_stax,pad_endx,tra_wid,pad_ext,flip_vec):
                
    pad_sta= pad_stax[2,:]
    pad_end= pad_endx[0,:]
            
    s8mil= 0.2032
#    tra_wid= np.array([s8mil/2,s8mil/2,s8mil/2])
    
    # sweep curve generation
    
    
    x= np.linspace(pad_sta[0],pad_end[0],Npb)
    y= np.zeros_like(x)
    
    for i in range(Npb):
        y[i]= create_straight_path_function(x[i],pad_sta,pad_end,Npb,pad_ext)
    
    
    Lpath= np.zeros((x.shape[0],3))
    Lpath[:,0]=x
    Lpath[:,1]=y
    
    # sweep curve generation
    
    Lcurve= np.zeros((0,3))
    for i in range(tra_wid.size):
        p1= np.array([0,-tra_wid[i]/2+s8mil*(i-1),0])
        p2= np.array([0,+tra_wid[i]/2+s8mil*(i-1),0])
        Lcurve= np.vstack((Lcurve,p1,p2))    
        
    colx,symx= sts_matplotlib.set_good_colors_markers()
        
    Nthe= Lpath.shape[0]
    
    Ldiff=np.diff(Lpath,axis=0)
    Ldiffn= Ldiff/np.linalg.norm(Ldiff,axis=1)[:,None]
    
    rotAngle=np.rad2deg(np.arcsin(np.dot(Ldiffn,np.array([0,1,0]))))
    theRot= np.append(0,rotAngle)
    theRot[-1]=0
    
    Lfullc= np.zeros((0,3))
    
    for i in range(Nthe):
        Ltemp= sts_vector.rotate_around_vector(np.array([0,0,1]),-theRot[i],Lcurve)+Lpath[i,:]    
        Lfullc= np.vstack((Lfullc,Ltemp))
    
    
    plt.figure(1)
    for j in range(1):
        plt.plot(Lcurve[:,0],Lcurve[:,1],'rs')
        plt.plot(Lpath[:,0],Lpath[:,1],c=colx[j],lw=2,alpha=0.2)
        plt.plot(Lfullc[:,0],Lfullc[:,1],'.')
        plt.axis('equal')
    #plt.axis([156.4292-30,156.4292+30,-145.95127-30,-145.95127+30]);    
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid('on')
    
      
    # Split the data per curve
    
    Ntur=3
    
    Cpoly= ''
    Lp= np.zeros((0,2))
    Lpointset=[]
    
    for i in range(Ntur):
        inx= 2*i    
        trackf= Lfullc[inx+0::6,0:2]
        trackb= Lfullc[inx+1::6,0:2]
        L1= np.vstack((trackf,np.flipud(trackb)))
        L2= np.vstack((L1,trackf[0,:]))
        print(i,L1.shape,L2.shape)
    
        C= create_points_to_msklist_turbo(L2,flip_vec)        
        Cpoly = Cpoly+C
    
        Lp= np.vstack((Lp,L2))
        Lpointset.append(L2)
    
    
    #####################################
    # Create the header
    #####################################
    
    header='(module '+modname+' (layer F.Cu) (tedit 5A269AB6) \
      (fp_text reference TXA3 (at 0 1.2 90) (layer F.SilkS) \
        (effects (font (size 0.4 0.4) (thickness 0.1))) \
      ) \
      (fp_text value TX_ANT_2X2 (at -2.2 3 90) (layer F.SilkS) \
        (effects (font (size 0.5 0.5) (thickness 0.125))) \
      )\
    \n'
    
    
    #####################################
    # Create the pins
    #####################################
    
    padl_all= np.vstack((pad_stax,pad_endx))*flip_vec
    padn_all= pad_names_sta+pad_names_end
    
    Pstri= ''
    for i in range(len(padn_all)):
        C= create_pad(padl_all[i,:],padn_all[i])
        Pstri=Pstri+C
    
    Tot_string= header+Cpoly+Pstri+')'
    
    fname= modname+'.kicad_mod'
    f = open(fname,"w")
    f.write(Tot_string)
    f.close()

    return Lpointset


def create_blind_s_bend(deltaX,deltaY,flip_param):

    modname= 'temp'

    s8mil= 0.2032
    
    pad_names_sta= ['5','6','4']
    pad_names_end= ['1','3','2']
            
    pad_stax=np.array([[+deltaX/2, deltaY/2+s8mil],[+deltaX/2, deltaY/2-s8mil],[+deltaX/2, deltaY/2]]) # high low mid
    pad_endx=np.array([[-deltaX/2, -(deltaY/2)],[-deltaX/2, -(deltaY/2+s8mil)],[-deltaX/2, -(deltaY/2-s8mil)]]) # mid, high, low
    
    #flip_param= np.array([1,1])
        
    tra_wid= np.array([s8mil/2,s8mil/2,s8mil/2])
    
    pad_ext= 0.3
    Npb= 101
    
    Lp= create_rx_system_bends(modname,pad_names_sta,pad_names_end,Npb,pad_stax,pad_endx,tra_wid,pad_ext,flip_param)

    return Lp

def create_blind_s_bend_general(deltaX,deltaY,pad_ext,flip_param):

    modname= 'temp'

    s8mil= 0.2032
    
    pad_names_sta= ['5','6','4']
    pad_names_end= ['1','3','2']
            
    pad_stax=np.array([[+deltaX/2, deltaY/2+s8mil],[+deltaX/2, deltaY/2-s8mil],[+deltaX/2, deltaY/2]]) # high low mid
    pad_endx=np.array([[-deltaX/2, -(deltaY/2)],[-deltaX/2, -(deltaY/2+s8mil)],[-deltaX/2, -(deltaY/2-s8mil)]]) # mid, high, low
    
    #flip_param= np.array([1,1])
        
    tra_wid= np.array([s8mil/2,s8mil/2,s8mil/2])
    
    #pad_ext= 0.3
    Npb= 101
    
    Lp= create_rx_system_bends(modname,pad_names_sta,pad_names_end,Npb,pad_stax,pad_endx,tra_wid,pad_ext,flip_param)

    return Lp


def poly_to_kicadmod(poly,modname,flip_vec,padn,padl):

    Cpoly= ''
    
    N= len(poly)
    
    for i in range(N):
        C= create_points_to_msklist_turbo(poly[i],flip_vec)        
        Cpoly = Cpoly+C
    
    #####################################
    # Create the header
    #####################################
    
    header='(module '+modname+' (layer F.Cu) (tedit 5A269AB6) \
      (fp_text reference TXA3 (at 0 1.2 90) (layer F.SilkS) \
        (effects (font (size 0.4 0.4) (thickness 0.1))) \
      ) \
      (fp_text value TX_ANT_2X2 (at -2.2 3 90) (layer F.SilkS) \
        (effects (font (size 0.5 0.5) (thickness 0.125))) \
      )\
    \n'
    
    
    #####################################
    # Create the pins
    #####################################

        
    Pstri= ''
    for i in range(len(padn)):
        C= create_pad(padl[i,:],padn[i])
        Pstri=Pstri+C
    
    Tot_string= header+Cpoly+Pstri+')'
    
    fname= modname+'.kicad_mod'
    f = open(fname,"w")
    f.write(Tot_string)
    f.close()

    return


def poly_to_shift_origin(poly,padl,shift_vec,flip_vec):
    
    N= len(poly)
    
    coly=[]
    
    for i in range(N):
        temp= poly[i]*flip_vec-shift_vec        
        coly.append(temp)

    cadl= padl*flip_vec-shift_vec
                
    return coly,cadl


def poly_to_gdstext(poly,streamname,fname):

    mainheader= 'HEADER 600\n'+ 'BGNLIB 11/28/2018 11:51:03 11/28/2018 11:51:03\n'+'LIBNAME LIB\n'+'UNITS 1 1e-006\n\n'+ 'BGNSTR 11/28/2018 11:51:03 11/28/2018 11:51:03\n'+ 'STRNAME '+streamname+'\n\n'

    polyheader= 'BOUNDARY\n'+ 'LAYER 5\n'+ 'DATATYPE 0\n' + 'XY '       
    polyfooter= 'ENDEL\n'

    mainfooter= 'ENDSTR\n'+ 'ENDLIB\n'
    
    N= len(poly)
    
    strall=''
    for i in range(N):        
        polyint= np.round(poly[i]*1e3).astype('int')        
        M= polyint.shape[0]        
        straccum= polyheader
        for j in range(M):
            strx= str(polyint[j,0])+' : '+str(polyint[j,1])+'\n'
            straccum= straccum+strx
        straccum= straccum+polyfooter+'\n'
        strall= strall+straccum
    
    totstring= mainheader+strall+mainfooter

    xname= fname+'.txt'
    f = open(xname,"w")
    f.write(totstring)
    f.close()
    
    return


def create_straight_vline(w,s,dY):
    
    poly=[]
    basepoly= np.array([[-w/2,-dY/2],[+w/2,-dY/2],[+w/2,+dY/2],[-w/2,+dY/2],[-w/2,-dY/2]])
        
    for i in range(3):
        poly.append(basepoly+np.array([(i-1)*(w+s),0]))

    return poly    
        