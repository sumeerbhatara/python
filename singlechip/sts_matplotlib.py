# -*- coding: utf-8 -*-
"""
Created on Mon Oct 30 11:39:27 2017

@author: Apu
"""

import numpy as np
import matplotlib.pyplot as plt

    
def plot_s11(freq,S11,S11_dB,Zo,fig_no):

    angx= np.arctan(S11)
    magx= np.abs(S11)
        
    plt.figure(fig_no) 

    ax = plt.subplot(121, projection='polar')  
    ax.plot(angx,magx,'-o', color='r', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(0) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(0) 
    ax.set_ylim(0,1) 
    ax.set_yticks(range(0, 1, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Smith", va='bottom')

    ax = plt.subplot(122)
    plt.plot(freq/1e9,S11_dB)
    plt.xlabel('Frequency (GHz)')
    plt.ylabel('S11 (dB20)')
    plt.grid('on')

    return


def plot_pattern(Nphi,Pat_Matrix,fig_no):

    plt.figure(fig_no)
    hexp,csym= set_good_colors_markers()
    for i in range(Nphi-1):
        plt.plot(Pat_Matrix[:,0],Pat_Matrix[:,i+1],color=hexp[i],marker=csym[i],linewidth=2,ms=8,markevery=4)
    plt.legend(np.linspace(0,180,Nphi).astype('str'))
    plt.axis([-90,+90,-20,50]); plt.grid(True)
    plt.xticks(fontsize=14); plt.yticks(fontsize=14)
    plt.xlabel('Theta (degrees)',fontsize=14); plt.ylabel('dB20n',fontsize=14)
        
    return


def plot_pattern_polar_simple(angt,spat,fig_no):

    angx= np.deg2rad(angt)
        
    plt.figure(fig_no) 

    ax = plt.subplot(121, projection='polar')  
    ax.plot(angx,spat[:,0],'-', color='r', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(0) 
    ax.set_ylim(-30,00) 
    ax.set_yticks(range(-30, 0, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("TXSA, phi=0", va='bottom')

    ax = plt.subplot(122, projection='polar')  
    ax.plot(angx,spat[:,1],'-', color='m', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(0) 
    ax.set_ylim(-30,00) 
    ax.set_yticks(range(-30, 0, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("TXSA, phi=90", va='bottom')


    return


def plot_pattern_rect(Nphi,sant,fig_no):

    hexp,csym= set_good_colors_markers()
    data= sant['TXSA_RXSA_Allpat']
    thetax= data[:,0]
    Pat_Matrix= data[:,1:]

    plt.figure(fig_no)

    plt.subplot(1,3,1)    
    for i in range(Nphi-1):
        plt.plot(thetax,Pat_Matrix[:,i+0],color=hexp[i],linewidth=2,ms=8,markevery=4)
    plt.legend(np.linspace(0,180,Nphi).astype('str'))
    plt.axis([-90,+90,-20,20]); plt.grid(True)
    plt.xticks(fontsize=14); plt.yticks(fontsize=14)
    plt.xlabel('Theta (degrees)',fontsize=14); plt.ylabel('dB20n',fontsize=14)
    plt.title("TXSA")

    plt.subplot(1,3,2)    
    for i in range(Nphi-1):
        plt.plot(thetax,Pat_Matrix[:,i+2],color=hexp[i],linewidth=2,ms=8,markevery=4)
    plt.legend(np.linspace(0,180,Nphi).astype('str'))
    plt.axis([-90,+90,-20,20]); plt.grid(True)
    plt.xticks(fontsize=14); plt.yticks(fontsize=14)
    plt.xlabel('Theta (degrees)',fontsize=14); plt.ylabel('dB20n',fontsize=14)
    plt.title("RXSA")

    plt.subplot(1,3,3)    
    for i in range(Nphi-1):
        plt.plot(thetax,Pat_Matrix[:,i+4],color=hexp[i],linewidth=2,ms=8,markevery=4)
    plt.legend(np.linspace(0,180,Nphi).astype('str'))
    plt.axis([-90,+90,10,50]); plt.grid(True)
    plt.xticks(fontsize=14); plt.yticks(fontsize=14)
    plt.xlabel('Theta (degrees)',fontsize=14); plt.ylabel('dB20n',fontsize=14)
    plt.title("Full Array")
        
    return


def plot_pattern_polar(sant,fig_no):

    data= sant['TXSA_RXSA_Allpat']
    angx= np.deg2rad(data[:,0])
        
    plt.figure(fig_no) 

    ax = plt.subplot(231, projection='polar')  
    ax.plot(angx,data[:,1],'-', color='b', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(15) 
    ax.set_ylim(-10,15) 
    ax.set_yticks(range(-10, 15, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("TXSA, phi=0", va='bottom')

    ax = plt.subplot(234, projection='polar')  
    ax.plot(angx,data[:,2],'-', color='r', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(15) 
    ax.set_ylim(-10,15) 
    ax.set_yticks(range(-10, 15, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("TXSA, phi=90", va='bottom')

    ax = plt.subplot(232, projection='polar')  
    ax.plot(angx,data[:,3],'-', color='b', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(15) 
    ax.set_ylim(-10,15) 
    ax.set_yticks(range(-10, 15, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("RXSA, phi=0", va='bottom')

    ax = plt.subplot(235, projection='polar')  
    ax.plot(angx,data[:,4],'-', color='r', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(15) 
    ax.set_ylim(-10,15) 
    ax.set_yticks(range(-10, 15, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("RXSA, phi=90", va='bottom')

    ax = plt.subplot(233, projection='polar')  
    ax.plot(angx,data[:,5],'-', color='b', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(70) 
    ax.set_ylim(30,70) 
    ax.set_yticks(range(30, 70, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Full Array, phi=0", va='bottom')

    ax = plt.subplot(236, projection='polar')  
    ax.plot(angx,data[:,6],'-', color='r', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(70) 
    ax.set_ylim(30,70) 
    ax.set_yticks(range(30, 70, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Full Array, phi=90", va='bottom')
        
    plt.show()    

    return


def plot_pattern_polar_scan(sant,fig_no):

    data= sant[0,:,:]
    angx= np.deg2rad(data[:,0])
        
    plt.figure(fig_no) 

    ax = plt.subplot(231, projection='polar')  
    ax.plot(angx,data[:,5],'-', color='b', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(70) 
    ax.set_ylim(30,70) 
    ax.set_yticks(range(30, 70, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Boresight, phi=0", va='bottom')

    ax = plt.subplot(234, projection='polar')  
    ax.plot(angx,data[:,6],'-', color='r', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(70) 
    ax.set_ylim(30,70) 
    ax.set_yticks(range(30, 70, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Boresight, phi=90", va='bottom')

    data= sant[1,:,:]

    ax = plt.subplot(232, projection='polar')  
    ax.plot(angx,data[:,5],'-', color='b', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(70) 
    ax.set_ylim(30,70) 
    ax.set_yticks(range(30, 70, 5))  
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Azimuth Max, phi=0", va='bottom')

    ax = plt.subplot(235, projection='polar')  
    ax.plot(angx,data[:,6],'-', color='r', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(70) 
    ax.set_ylim(30,70) 
    ax.set_yticks(range(30, 70, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Azimuth Max, phi=90", va='bottom')

    data= sant[2,:,:]

    ax = plt.subplot(233, projection='polar')  
    ax.plot(angx,data[:,5],'-', color='b', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(70) 
    ax.set_ylim(30,70) 
    ax.set_yticks(range(30, 70, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Elevation Max, phi=0", va='bottom')

    ax = plt.subplot(236, projection='polar')  
    ax.plot(angx,data[:,6],'-', color='r', linewidth=2,alpha=0.6)     
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(70) 
    ax.set_ylim(30,70) 
    ax.set_yticks(range(30, 70, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("Elevation Max, phi=90", va='bottom')
        
    plt.show()    

    return


def set_good_colors_markers():
    heco= ['blue','red','black','magenta','green','cyan','firebrick','indigo','crimson','darkgrey','gold','olive','maroon','rosybrown','peru','deeppink','lime']
    mark= ['o', 'v','^', '<', '>', '8', 's','p','*','h','H','D','d','o','s','1','2','3','4']
    return heco*1000,mark*1000    


def plot_antenna_direct_retired(sant,fig_no):
    """ Plot the antenna array    
    """

    LRXMAs= sant['Ant_RX_Center']
    LTXMAs= sant['Ant_TX_Center']
    Ant_RX_Shapes= sant['Ant_RX_Shapes']
    Ant_TX_Shapes= sant['Ant_TX_Shapes']

    Ntx= Ant_TX_Shapes.shape[0]
    Nrx= Ant_RX_Shapes.shape[0]

    plt.figure(fig_no,figsize=(8,8))    
    
    for i in range(0,Ntx,5):
        plt.plot(Ant_TX_Shapes[i:i+5,0],Ant_TX_Shapes[i:i+5,1],lw=2,c='r',alpha=1.0)

    for i in range(0,Nrx,5):
        plt.plot(Ant_RX_Shapes[i:i+5,0],Ant_RX_Shapes[i:i+5,1],lw=2,c='b',alpha=1.0)

    for k in range(LTXMAs.shape[0]):
        plt.plot(LTXMAs[k,0],LTXMAs[k,1],marker='s',c='k',ms=4)

    for k in range(LRXMAs.shape[0]):
        plt.plot(LRXMAs[k,0],LRXMAs[k,1],marker='o',c='g',ms=4)
            
    plt.gca().set_aspect('equal', adjustable='box')        
    plt.xticks(fontsize=10); plt.yticks(fontsize=10)
    plt.xlabel('X meter',fontsize=10); plt.ylabel('Y meter',fontsize=10); plt.grid(True)
            
    return


def plot_antenna_direct(sant,Nic,ic_xpitch,fig_no):
    """ Plot the antenna array    
    """

    LRXMAs= sant['Ant_RX_Center']
    LTXMAs= sant['Ant_TX_Center']
    Ant_RX_Shapes= sant['Ant_RX_Shapes']
    Ant_TX_Shapes= sant['Ant_TX_Shapes']

    Ntx= Ant_TX_Shapes.shape[0]
    Nrx= Ant_RX_Shapes.shape[0]
    
    ICx= 6.5
    ICy= 4.5
    yshift= 0
    ICp= np.array([ic_xpitch,0])
    ICloc= np.array([-(Nic-1)*ICp[0]/2,yshift])
                 
    IC= np.array([[-ICx/2,-ICy/2],[+ICx/2,-ICy/2],[+ICx/2,+ICy/2],[-ICx/2,+ICy/2],[-ICx/2,-ICy/2]])
    
    plt.figure(fig_no,figsize=(8,8))    

    for i in range(Nic):
        ICx= (IC+ICloc+ICp*i)*1e-3
        plt.fill(ICx[:,0],ICx[:,1],lw=1,c='tab:grey',alpha=0.8)
    
    for i in range(0,Ntx,5):
        plt.fill(Ant_TX_Shapes[i:i+5,0],Ant_TX_Shapes[i:i+5,1],lw=1,c='r',alpha=0.5)

    for i in range(0,Nrx,5):
        plt.fill(Ant_RX_Shapes[i:i+5,0],Ant_RX_Shapes[i:i+5,1],lw=1,c='b',alpha=0.5)

    for k in range(LTXMAs.shape[0]):
        plt.plot(LTXMAs[k,0],LTXMAs[k,1],marker='s',c='k',ms=4)

    for k in range(LRXMAs.shape[0]):
        plt.plot(LRXMAs[k,0],LRXMAs[k,1],marker='o',c='g',ms=4)
            
    plt.gca().set_aspect('equal', adjustable='box')        
    plt.xticks(fontsize=10); plt.yticks(fontsize=10)
    plt.xlabel('X meter',fontsize=10); plt.ylabel('Y meter',fontsize=10); plt.grid(True)
            
    return


def plot_antenna_direct_retired_defunct(Ant_TX_Shapes,Ant_RX_Shapes,LTXMA,LRXMA,lamo):
    """ Plot the antenna array    
    """

    LRXMAs= LRXMA*lamo
    LTXMAs= LTXMA*lamo

    Ntx= Ant_TX_Shapes.shape[0]
    Nrx= Ant_RX_Shapes.shape[0]

    plt.figure(100,figsize=(12,12))    
    
    for i in range(0,Ntx,5):
        plt.plot(Ant_TX_Shapes[i:i+5,0],Ant_TX_Shapes[i:i+5,1],lw=2,c='r',alpha=1.0)

    for i in range(0,Nrx,5):
        plt.plot(Ant_RX_Shapes[i:i+5,0],Ant_RX_Shapes[i:i+5,1],lw=2,c='b',alpha=1.0)

    for k in range(LTXMA.shape[0]):
        plt.plot(LTXMAs[k,0],LTXMAs[k,1],marker='s',c='k',ms=4)

    for k in range(LRXMA.shape[0]):
        plt.plot(LRXMAs[k,0],LRXMAs[k,1],marker='o',c='g',ms=4)
            
    plt.gca().set_aspect('equal', adjustable='box')        
    plt.xticks(fontsize=14); plt.yticks(fontsize=14)
    plt.xlabel('X meter',fontsize=14); plt.ylabel('Y meter',fontsize=14); plt.grid(True)
            
    return


def plot_sts_graph(G,Asize,fig_no):
    """Plot a rectangular graph.
    
    Keyword arguments:
    """

    plt.figure(fig_no,figsize=(12,12))

    maxv= max(Asize[0],Asize[1])

    inx= np.arange(0,Asize[0]*Asize[1])
    inx_2d= np.unravel_index(inx,Asize)    
    plt.plot(inx_2d[1],inx_2d[0],'bo',ms=10)

    for p in G.edges():
        inx_2d_a= np.unravel_index(p[0],Asize) 
        inx_2d_b= np.unravel_index(p[1],Asize)
#        print(p,inx_2d_a,inx_2d_b)
        xcord= np.array([inx_2d_a[1],inx_2d_b[1]])
        ycord= np.array([inx_2d_a[0],inx_2d_b[0]])
        plt.plot(xcord,ycord,'-m',lw=3,alpha=0.6)
    
    plt.grid('on')    
    plt.axis('equal')
    plt.gca().set_aspect('equal', adjustable='box')
    plt.axis([-2,maxv+1,-2,maxv+1])

    return


def show_rcs_plot(data,obje,fig_no):
        
    plt.figure(fig_no) 
    ax = plt.subplot(111, projection='polar')  
    ax.plot(np.deg2rad(data[:,0]),data[:,1],'-', color='b', linewidth=2) 
    ax.plot(np.deg2rad(obje[:,0])+np.pi/2,obje[:,1],'.', color='m',alpha=0.2) 
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(20) 
    ax.set_ylim(-30,30) 
    ax.set_yticks(range(-30, 30, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("RCS with Ey (dBsm)", va='bottom') 
    plt.show()    

    return


def show_rcs_plot_gesture(data,obje,fig_no):
        
    plt.figure(fig_no) 
    ax = plt.subplot(111, projection='polar')  
    ax.plot(np.deg2rad(data[:,0]),data[:,1],'-', color='b', linewidth=2) 
    ax.plot(np.deg2rad(obje[:,0])+np.pi/2,obje[:,1],'.', color='m',alpha=0.1) 
    ax.set_theta_offset(np.pi/2) 
    ax.set_theta_direction(-1) 
    ax.set_rmax(0) 
    ax.set_ylim(-30,0) 
    ax.set_yticks(range(-30, 0, 5)) 
    ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
    ax.grid(True) 
    ax.set_title("RCS with Ey (dBsm)", va='bottom') 
    plt.show()    

    return


def plot_rcs_image(s_rcs_image,key):
    import matplotlib as mpl

    zfaces= s_rcs_image['visfun']
    TF= s_rcs_image['TF']
    Vc= s_rcs_image['V']
    R= s_rcs_image['Nodes']

    if (key=='CUSTOM'):    
        V = Vc+np.array([0,0,20])
    else:
        V = Vc+np.array([0,0,0])
            
    plt.figure(301,figsize=(12,5))
    plt.gca().set_aspect('equal')
    norm = mpl.colors.Normalize(vmin=0,vmax=1)
    zfacex= np.ones(R.shape[0])-0.6 
    plt.tripcolor(V[:,0]/V[:,2],V[:,1]/V[:,2],TF,norm=norm,facecolors=zfaces, edgecolors='k',alpha=1,cmap=plt.cm.YlOrRd)
    plt.colorbar(orientation="vertical")
    plt.tripcolor(V[:,0]/V[:,2],V[:,1]/V[:,2],R ,norm=norm,facecolors=zfacex, edgecolors='',alpha=0.10,cmap=plt.cm.Blues)
    plt.title('Polarization: VV')
    plt.xlabel('x axis (camera projection)')
    plt.ylabel('y axis (camera projection)')
    plt.grid('on')
    plt.axis([-0.20,0.20,-0.14,0.14])
    plt.show()

    return


def plot_range_fft(s_range_fft): 

    colx,symx= set_good_colors_markers()

    distx= s_range_fft['distx']   
    data_se= s_range_fft['brxs_sensor_dBm']
    data_bf= s_range_fft['brxs_beamfo_dBm']
    
    maxx= np.amax(distx)
    
    plt.figure(1001)
    plt.subplot(2,1,1)
    plt.title('ADC output dBm - per sensor plot')
    for i in range(4):
        plt.plot(distx,data_se[:,i],colx[i],lw=2,alpha=0.5)
    plt.axis([0,maxx,-120,20]);
    plt.xlabel('Distance: meter')
    plt.ylabel('Received Power Spectrum (dBm)')
    plt.grid('on')

    plt.subplot(2,1,2)
    plt.title('ADC output dBm - beam former output plot')
    for i in range(data_bf.shape[1]-1):
        plt.plot(distx,data_bf[:,i],colx[i],lw=2,alpha=0.5)
    plt.axis([0,maxx,-120,20]);
    plt.xlabel('Distance: meter')
    plt.ylabel('Received Power Spectrum (dBm)')
    plt.grid('on')
    
    return
    
    
def plot_range_fft_regular(s_range_fft):

    colx,symx= set_good_colors_markers()

    distx= s_range_fft['distx']   
    data_se= s_range_fft['brxs_sensor_dBm']
    data_bf= s_range_fft['brxs_beamfo_dBm']
    
    Ntx= data_se.shape[0]
    Nrx= data_se.shape[1]
        
    maxx= np.amax(distx)
    
    plt.figure(1001)
    plt.subplot(2,1,1)
    plt.title('ADC output dBm - per sensor plot')
    for i in range(Nrx):
        plt.plot(distx,data_se[0,i,:],colx[i],lw=2,alpha=0.5)
    plt.axis([0,maxx,-80,60]);
    plt.xlabel('Distance: meter')
    plt.ylabel('Received Power Spectrum (dBm)')
    plt.grid('on')

    plt.subplot(2,1,2)
    plt.title('ADC output dBm - beam former output plot')
    for i in range(Nrx):
        plt.plot(distx,data_bf[0,i,:],colx[i],lw=2,alpha=0.5)
    plt.axis([0,maxx,-80,60]);
    plt.xlabel('Distance: meter')
    plt.ylabel('Received Power Spectrum (dBm)')
    plt.grid('on')

    return 
    
    
def create_contour(X,Y,Z,clevels,pno):
    from matplotlib import cm    
    plt.figure(pno)
    
    CS = plt.contour(X,Y,Z,clevels,cmap=cm.jet)    
    plt.clabel(CS, inline=1, fmt = '%4.1f', fontsize=9,colors='m')
    plt.title('Contour Plot')
    plt.axis('equal')
#    plt.axis([-25, +25, -25, +25])
    plt.gca().set_aspect('equal', adjustable='box')
#    mngr = plt.get_current_fig_manager()
#    mngr.window.setGeometry(0,600,800,600)
    plt.grid(True)
    plt.show()   


def create_contour_coverage(X,Y,Z,clevels,FOVx,maxX,pno):
    from matplotlib import cm    

    plt.figure(pno)

    FOVr= np.deg2rad(FOVx)
    Zmax= maxX/np.tan(FOVr)        
    
    CS = plt.contour(X,Y,Z,clevels,cmap=cm.jet)    
    plt.clabel(CS, inline=1, fmt = '%4.1f', fontsize=9,colors='m')
    plt.plot([0,+maxX], [0,Zmax],color='y',lw=2,alpha=0.6)
    plt.plot([0,-maxX], [0,Zmax],color='y',lw=2,alpha=0.6)
    plt.title('Contour Plot')
    plt.axis('equal')
#    plt.axis([-25, +25, -25, +25])
    plt.gca().set_aspect('equal', adjustable='box')
#    mngr = plt.get_current_fig_manager()
#    mngr.window.setGeometry(0,600,800,600)
    plt.grid()
    plt.show()   

def plot_surface(X,Y,Z,csymb,pno):

    from matplotlib import pyplot as plt
    from mpl_toolkits.mplot3d import axes3d               
    fig = plt.figure(pno)
    ax = fig.add_subplot(111, projection='3d')    
    ax.scatter(X,Y,Z,'r.',alpha=0.4)               
    ax.set_xlabel('X Label')
    ax.set_ylabel('Y Label')
    ax.set_zlabel('Z Label')    
    plt.show()

    return        