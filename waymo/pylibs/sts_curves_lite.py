# -*- coding: utf-8 -*-
"""
Created on Mon Feb  4 21:51:37 2019

@author: Apu
"""
import sys
sys.path.append("..")

import numpy as np
import re
import matplotlib.pyplot as plt
from pylibs import sts_matplotlib
from pylibs import sts_curves
from scipy import interpolate
import json
import os
import shutil

def sts_stitch(inpstr,inpfloat):
    
    N= len(inpstr)
    
    combstr= []
    
    for i in range(N):
        
        mystr= inpstr[i]+': '+str(np.round(inpfloat[i],3))
        combstr.append(mystr)
    
    return combstr


def sts_load_board_control_file(fname):
    
################################
# Reading the board description
################################

    #fname= 'board_file_root.txt'
    
    bdict={}
    
    
    with open(fname) as myfile:
        container = myfile.read()
    
    myfile.close()
    
    content= re.sub('[ \t]+', ' ',container)
        
    pall=[line for line in content.split('\n') if line.strip() != '']
    
    ################################
    # Reading IC section
    ################################
    
    keyn= ['IC']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')]        
    
    N= len(pantf)
    
    pantx= pantf[0].strip().split()
    bdict['ICx']= float(pantx[0])
    bdict['ICy']= float(pantx[1])
    
    pantx= pantf[1].strip().split()
    bdict['ICp']= float(pantx[0])

    pantx= pantf[2].strip().split()
    bdict['PNe']= float(pantx[0])
        
    ICloc=np.zeros((N-3,2))
    
    for i in range(3,N):
        strx= pantf[i].strip().split()    
        ICloc[i-3,:]= np.array([float(strx[0]),float(strx[1])])
    
    bdict['ICl']= ICloc


    ################################
    # Reading Ballout section
    ################################
    
    keyn= ['BALLOUT']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')]        
    
    N= len(pantf)
    
    pantx= pantf[0].strip().split()
    bdict['paddia']= float(pantx[0])
            
    ICloc=np.zeros((N-1,2))
    
    ballnames=[]
    
    for i in range(1,N,1):
        strx= pantf[i].strip().split()    
        ICloc[i-1,:]= np.array([float(strx[0]),float(strx[1])])
        ballnames.append(strx[2].strip())
    
    bdict['ballloc']= ICloc
    bdict['ballnames']= ballnames


    ################################
    # Reading Balun section
    ################################
    
    keyn= ['BALUN']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')]        
    
    N= len(pantf)
    
    pantx= pantf[0].strip().split()
    bdict['portstart']= float(pantx[0])
    sa_file= pantf[1].strip().split()[0]
    um2mm= float(pantf[2].strip().split()[0])
    
    print('I am at Balun ',um2mm)
        
    poly_temp= sts_curves.parse_gds(sa_file)
            
    balun_poly= sts_curves.scale_gds(poly_temp,um2mm,1,12101)

    bdict['BalunPoly']= balun_poly
    bdict['BalunReleaseFile']= sa_file
            
    BalunOrient=np.zeros((N-3,2))
    
    ballnames=[]
    
    for i in range(3,N,1):
        strx= pantf[i].strip().split()    
        BalunOrient[i-3,:]= np.array([float(strx[0]),float(strx[1])])
    
    bdict['BalunOrient']= BalunOrient
        
    ################################
    # Reading Antenna section
    ################################
    
    keyn= ['ANTENNA']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')] 
    
    N= len(pantf)

    bdict['ANs']= float(pantf[2].strip().split()[0])
    sa_file= pantf[0].strip().split()[0]
    um2mm= float(pantf[1].strip().split()[0])
    bdict['AntennaReleaseFile']= sa_file
    
#    print(um2mm)
    
    poly_temp= sts_curves.parse_gds(sa_file)
    
    #print(poly_temp)
        
    antenna_poly= sts_curves.scale_gds(poly_temp,um2mm,1,1211)

#    print(antenna_poly)
    
    bdict['SAp']= antenna_poly
            
    ANloc=np.zeros((N-3,2))
    ANori=np.zeros(N-3,dtype='int')
    
    bdict['ANname']=[]
    
    for i in range(3,N):
        strx= pantf[i].strip().split()    
        ANloc[i-3,:]= np.array([float(strx[0]),float(strx[1])])
        ANori[i-3]= int(strx[2])
        bdict['ANname'].append(strx[3])
    
    bdict['ANl']= ANloc
    bdict['ANo']= ANori

    ################################
    # Reading Dummy section
    ################################
    
    keyn= ['DUMMY']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')] 
    
    N= len(pantf)
            
    DUloc=np.zeros((N,2))
    DUori=np.zeros(N,dtype='int')
    
    bdict['DUname']=[]
    
    for i in range(N):
        strx= pantf[i].strip().split()    
        DUloc[i,:]= np.array([float(strx[0]),float(strx[1])])
        DUori[i]= int(strx[2])
        bdict['DUname'].append(strx[3])
    
    bdict['DUl']= DUloc
    bdict['DUo']= DUori
    
    ################################
    # Reading Track section
    ################################
    
    keyn= ['TRACK']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')] 
    
    N= len(pantf)
    
    pantx= pantf[0].strip().split()
    bdict['TRw']= np.array([float(pantx[0]),float(pantx[1]),float(pantx[2])])
    pantx= pantf[1].strip().split()
    bdict['TRs']= np.array([float(pantx[0]),float(pantx[1])])
    
    ################################
    # Reading Netlist section
    ################################
    
    keyn= ['NETLIST']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')] 
    
    N= len(pantf)
        
    pathseq=[]
    for i in range(0,N):
        strx= pantf[i].strip().split()
        Npieces= len(strx)
        seq=[]
        for j in range(Npieces):
            w= [int(strx[j][0:3]),strx[j][3:5],int(strx[j][5:8])]
            seq.append(w)
        pathseq.append(seq)
                        
    bdict['NLd']= pathseq

    ################################
    # Reading Interior points
    ################################
   
    keyn= ['INTPTS']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')] 
    
    N= len(pantf)

    INloc=np.zeros((N,2))
   
    for i in range(N):
        strx= pantf[i].strip().split()    
        INloc[i,:]= np.array([float(strx[0]),float(strx[1])])
    
    bdict['INp']= INloc    


    ################################
    # Reading Via 
    ################################
   
    keyn= ['VIA']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')] 
    
    N= len(pantf)

    strx= pantf[0].strip().split()    
    bdict['VIp']= float(strx[0])
    strx= pantf[1].strip().split()        
    bdict['VIs']= float(strx[0])

    ################################
    # Reading shieldpoly section
    ################################
    
    keyn= ['SHIELDPLY']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')]        
    
    N= len(pantf)
    
    shield_poly_xy= np.zeros((N,2))
        
    shield_poly=[]
    
    for i in range(N):
        data= pantf[i].strip().split(':')
        shield_poly_xy[i,:]= np.array([float(data[0]),float(data[1])])
    
    shield_poly.append(shield_poly_xy)
    
    bdict['shield_poly']= shield_poly

    ################################
    # Reading shieldpoly inside section
    ################################
    
    if (0):
    
        keyn= ['SHIELDPLYIN']
        
        for inx in range(len(keyn)):    
            g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
            g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
            pant= pall[g1[0]+1:g2[0]]        
            pantf= [word for word in pant if not word.startswith('#')]        
        
        N= len(pantf)
        
        shield_poly_xy= np.zeros((N,2))
            
        shield_poly=[]
        
        for i in range(N):
            data= pantf[i].strip().split(':')
            shield_poly_xy[i,:]= np.array([float(data[0]),float(data[1])])
        
        shield_poly.append(shield_poly_xy)
        
        bdict['shield_poly_inside']= shield_poly

#
    ################################
    # Reading TX switching section
    ################################
    
    keyn= ['TXSWORDER']
    
    try:
    
        for inx in range(len(keyn)):    
            g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
            g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
            pant= pall[g1[0]+1:g2[0]]        
            pantf= [word for word in pant if not word.startswith('#')] 
        
        N= len(pantf)
    
        temp_string_tx= re.sub(r'\s+', '',pantf[0]).split(',')
        bdict['txsworder']= list(map(int,temp_string_tx))
    
    except:
        
        print(keyn[0] + ' section not found')

    ################################
    # Reading RX switching section
    ################################
    
    keyn= ['RXSWORDER']
    
    try:
    
        for inx in range(len(keyn)):    
            g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
            g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
            pant= pall[g1[0]+1:g2[0]]        
            pantf= [word for word in pant if not word.startswith('#')] 
        
        N= len(pantf)
    
        temp_string_tx= re.sub(r'\s+', '',pantf[0]).split(',')
        bdict['rxsworder']= list(map(int,temp_string_tx))

    except:
        
        print(keyn[0] + ' section not found')

    ################################
    # Reading Beamformer section
    ################################

    if (0): # disbaled reading beam-former attributes to enable calling from UI    
        keyn= ['BEAMFORMER']
        
        try:
        
            for inx in range(len(keyn)):    
                g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
                g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
                pant= pall[g1[0]+1:g2[0]]        
                pantf= [word for word in pant if not word.startswith('#')] 
            
            N= len(pantf)
        
            temp_string_bf= re.sub(r'\s+', '',pantf[0]).split(',')
            bdict['beamformer']= list(map(float,temp_string_bf))
    
        except:
            
            print(keyn[0] + ' section not found')
        
#        
    ################################
    # Reading top
    ################################
   
    keyn= ['TOP']
    
    for inx in range(len(keyn)):    
        g1=[pall.index(i) for i in pall if 'BEGIN_'+keyn[inx] in i]
        g2=[pall.index(i) for i in pall if 'END_'+keyn[inx] in i]
        pant= pall[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')] 
    
    N= len(pantf)
    
    strx= pantf[0].strip().split()        
    bdict['VIo']= np.array([float(strx[0]),float(strx[1])])

    strx= pantf[1].strip().split()        
    bdict['VIASo']= np.array([float(strx[0]),float(strx[1])])
    
    strx= pantf[2].strip().split()        
    bdict['FLi']= np.array([int(strx[0]),int(strx[1])])
    strx= pantf[3].strip().split()        
    bdict['NPb']= int(strx[0])

    strx= pantf[4].strip().split()        
    bdict['RelFolder']= strx[0]

    strx= pantf[5].strip().split()        
    bdict['RelName']= strx[0]

    foldname= bdict['RelFolder']+bdict['RelName']+'\\'
    bdict['fullpath']= foldname

    if not os.path.exists(foldname):
        os.makedirs(foldname)
    else:
        print()
        print('----------------------------------------------------------------')
        print('Release folder '+foldname+ ' exists!---')
        print('----------------------------------------------------------------')
        uresponse= input('Type yes to over-write contents of the release folder '+foldname+'\n\n')
        
        if (uresponse=='yes'):
            print('\n\n release folder content will be over-written!!!!')
        else:
            print('No action taken - exiting')    
            print()        
            sys.exit(0)
            
#    with open(config_file_name, 'w') as fp:
#        json.dump(bdict, fp)
                    
    return bdict


def prepare_antenna_ma_data(bdict,ant_phase_center):

    N= ant_phase_center.shape[0]
    
    ANloctx= []
    ANnamtx= []
    ANlocrx= []
    ANnamrx= []
    
    for i in range(N):
        if ('TX' in bdict['ANname'][i]):
            ANloctx.append(ant_phase_center[i,:])
            ANnamtx.append(bdict['ANname'][i])
        elif ('RX' in bdict['ANname'][i]):
            ANlocrx.append(ant_phase_center[i,:])
            ANnamrx.append(bdict['ANname'][i])        


    Ltxrx= np.vstack((np.array(ANloctx),np.array(ANlocrx)))
    
    Ltxrxms= Ltxrx-np.mean(Ltxrx,axis=0)
            
    bdict['ANloctx']= Ltxrxms[0:len(ANloctx),:]
    bdict['ANlocrx']= Ltxrxms[len(ANloctx):,:]
    bdict['ANnamtx']= ANnamtx
    bdict['ANnamrx']= ANnamrx

    return


def copy_all_gdscomponents_to_release(fname,bdict):

    try:
        shutil.copy(bdict['BalunReleaseFile'],bdict['fullpath']+'Balun_Release_gds.txt')
        shutil.copy(bdict['AntennaReleaseFile'],bdict['fullpath']+'Antenna_Release_gds.txt')
        shutil.copy(fname,bdict['fullpath'])    
    except:
        print('errors in copying the release gds')

    try:        
        with open(bdict['fullpath']+'board.json', 'w') as fp:
            json.dump(bdict, fp)
    except:
        print('errors in savng the boad input as a json file')

    config_file_name= bdict['fullpath']+'\\board_input.npz'    
    np.savez(config_file_name,**bdict)
        
    return


def comp_rfic_pins(bdict):
    
    ICx= bdict['ICx']
    ICy= bdict['ICy']
                     
    IC= np.array([[-ICx/2,-ICy/2],[+ICx/2,-ICy/2],[+ICx/2,+ICy/2],[-ICx/2,+ICy/2],[-ICx/2,-ICy/2]])
    
    Nic= bdict['ICl'].shape[0]
    
    pins_xvals= (np.arange(4)-1.5)*bdict['ICp']
    
    Pin_TX= np.vstack((pins_xvals,bdict['PNe']*np.ones(4))).T
    Pin_RX= np.vstack((pins_xvals,-bdict['PNe']*np.ones(4))).T   
    Pin_TXRX= np.vstack((Pin_TX,Pin_RX))

    ic_poly=[]
    pins_all= np.zeros((0,2))
    for i in range(Nic):
        ICx= IC+bdict['ICl'][i,:]
        ic_poly.append(ICx)
        pins_all= np.vstack((pins_all,Pin_TXRX+bdict['ICl'][i,:]))
        
    return ic_poly,pins_all


def comp_rfic_poly(bdict):
    
    ICx= bdict['ICx']
    ICy= bdict['ICy']
                     
    IC= np.array([[-ICx/2,-ICy/2],[+ICx/2,-ICy/2],[+ICx/2,+ICy/2],[-ICx/2,+ICy/2],[-ICx/2,-ICy/2]])
        
    Pin_TXRX= bdict['ballloc']

    Nic= bdict['ICl'].shape[0]
    Npads= Pin_TXRX.shape[0]
    
    ball_pad_poly= create_generic_circle(bdict['paddia'])
    
    ic_poly=[]

    for i in range(Nic):
        ICx= IC+bdict['ICl'][i,:]
        ic_poly.append(ICx)

    for i in range(Nic):
        for j in range(Npads):
            ic_poly.append(bdict['ICl'][i,:]+Pin_TXRX[j,:]+ball_pad_poly)
        
    return ic_poly


def comp_antenna_pins(bdict):
    
    Nant= bdict['ANl'].shape[0]
    
    Ant_allpoly=[]
    ant_feeds= np.zeros((Nant,2))
    
    for i in range(Nant):
        Ano= (1-2*bdict['ANo'][i])
        Npoly= len(bdict['SAp'])
        ant_feeds[i,:]= bdict['ANl'][i,:]
        for j in range(Npoly):
            poly= bdict['SAp'][j]*Ano + bdict['ANl'][i,:]
            Ant_allpoly.append(poly)
            
    return Ant_allpoly,ant_feeds


def comp_balun_and_pins(bdict):

    Npoly= len(bdict['BalunPoly'])    
    Nbal= bdict['BalunOrient'].shape[0]
    Nic= bdict['ICl'].shape[0]    
    
    Pin_TXRX= bdict['ballloc']
    
    balun_poly=[]
    
    for i in range(Nic):
        for j in range(Nbal):
            for k in range(Npoly):
                polyx= bdict['BalunPoly'][k]*bdict['BalunOrient'][j,:]
                offsetx= bdict['ICl'][i,:]+Pin_TXRX[j,:]
                polyx= polyx+offsetx
                balun_poly.append(polyx)

    Pin_TXRX_shifted= np.zeros((Nbal,2))
    
    for j in range(Nbal):
        Pin_TXRX_shifted[j,:]= Pin_TXRX[j,:]+np.array([0,bdict['portstart']])*bdict['BalunOrient'][j,:]
                        
    pins_all= np.zeros((0,2))
    
    for i in range(Nic):
        pins_all= np.vstack((pins_all,Pin_TXRX_shifted+bdict['ICl'][i,:]))
            
    return balun_poly, pins_all


def comp_dummy_pins(bdict):
    
    Nant= bdict['DUl'].shape[0]
    
    Dum_allpoly=[]
    ant_feeds= np.zeros((Nant,2))
    
    for i in range(Nant):
        Ano= (1-2*bdict['DUo'][i])
        Npoly= len(bdict['SAp'])
        ant_feeds[i,:]= bdict['DUl'][i,:]
        for j in range(Npoly):
            poly= bdict['SAp'][j]*Ano + bdict['DUl'][i,:]
            Dum_allpoly.append(poly)
            
    return Dum_allpoly


def comp_antenna_phasecenter(bdict):
    
    ant_phase_center= bdict['ANl']-2*(bdict['ANo'][:,None]-0.5)*np.array([0,bdict['ANs']])[None,:]

    viacircle= create_via_circle(bdict)

    antphase_center_poly=[]
    
    for i in range(ant_phase_center.shape[0]):
        antphase_center_poly.append(ant_phase_center[i,:]+viacircle)
                    
    return ant_phase_center,antphase_center_poly


def build_curve_cos(pad_dir1,pad_dir2,pad_loc1,pad_loc2,Npb):
    
    if ((pad_dir1=='x') & (pad_dir2=='x')):
    
        delta= pad_loc2-pad_loc1
        amp= (pad_loc2+pad_loc1)/2
        T= delta[0]*2
        
        x= np.linspace(pad_loc1[0],pad_loc2[0],Npb)
        y= amp[1] + -(delta[1]/2)*np.cos(2*np.pi/T*(x-x[0]))
    
    elif ((pad_dir1=='y') & (pad_dir2=='y')):
    
        delta= pad_loc2-pad_loc1
        amp= (pad_loc2+pad_loc1)/2
        T= delta[1]*2
        
        y= np.linspace(pad_loc1[1],pad_loc2[1],Npb)
        x= amp[0] + -(delta[0]/2)*np.cos(2*np.pi/T*(y-y[0]))
    
    Lpath= np.vstack((x,y,np.zeros(Npb))).T
    Ldelta=np.diff(Lpath,axis=0)
    distx= np.cumsum(np.append(0,np.linalg.norm(Ldelta,axis=1)))

    if (1):
        plt.figure(1)
        plt.plot(x,y)
        plt.grid(True)
        plt.gca().set_aspect('equal', adjustable='box')
    
    return Lpath,distx


def build_curve_semicirc(pad_dir1,pad_dir2,pad_loc1,pad_loc2,Npb):
    """ 
    semi-circl which goes upwards only
  
    """
    
    pad_cent= (pad_loc2+pad_loc1)/2
    arc_radi= np.linalg.norm(pad_loc2-pad_cent)
    
    thetax= np.linspace(0,np.pi,Npb)
    
    if (pad_loc1[0]<=pad_loc2[0]):
        thetau= np.flipud(thetax)
    else:
        thetau= thetax 
    
    x= pad_cent[0]+arc_radi*np.cos(thetau)
    y= pad_cent[1]+arc_radi*np.sin(thetau)
    Lpath= np.vstack((x,y,np.zeros(Npb))).T
    Ldelta=np.diff(Lpath,axis=0)
    distx= np.cumsum(np.append(0,np.linalg.norm(Ldelta,axis=1)))
    
    if (1):
        plt.figure(1)
        plt.plot(x,y)
        plt.grid(True)
        plt.gca().set_aspect('equal', adjustable='box')
        
    return Lpath,distx


def build_curve_strline(pad_dir1,pad_dir2,pad_loc1,pad_loc2,Npb):
    """ 
    semi-circl which goes upwards only
  
    """
    
    if (pad_loc1[0]==pad_loc2[0]):
        # along y        
        x= np.zeros(Npb)+pad_loc1[0]
        y= np.linspace(pad_loc1[1],pad_loc2[1],Npb)        
    elif (pad_loc1[1]==pad_loc2[1]):
        # along x
        y= np.zeros(Npb)+pad_loc1[1]
        x= np.linspace(pad_loc1[0],pad_loc2[0],Npb)        

    Lpath= np.vstack((x,y,np.zeros(Npb))).T
    Ldelta=np.diff(Lpath,axis=0)
    distx= np.cumsum(np.append(0,np.linalg.norm(Ldelta,axis=1)))
                
    if (1):
        plt.figure(1)
        plt.plot(x,y)
        plt.grid(True)
        plt.gca().set_aspect('equal', adjustable='box')

    return Lpath,distx


def build_curve_strline_alpha(pad_dir1,pad_dir2,pad_loc1,pad_loc2,Npb):
    """ 
    semi-circl which goes upwards only
  
    """
    
    if (pad_loc1[0]==pad_loc2[0]):
        # along y
        x= np.array([pad_loc1[0],pad_loc1[0],pad_loc2[0]])
        y= np.array([pad_loc1[1],(pad_loc1[1]+pad_loc2[1])/2,pad_loc2[1]])
    elif (pad_loc1[1]==pad_loc2[1]):
        # along x
        print('I am here')
        y= np.array([pad_loc1[1],pad_loc1[1],pad_loc2[1]])
        x= np.array([pad_loc1[0],(pad_loc1[0]+pad_loc2[0])/2,pad_loc2[0]])

    Lpath= np.vstack((x,y,np.zeros(3))).T
    Ldelta=np.diff(Lpath,axis=0)
    distx= np.cumsum(np.append(0,np.linalg.norm(Ldelta,axis=1)))
                
    if (0):
        plt.figure(1)
        plt.plot(x,y)
        plt.grid(True)
        plt.gca().set_aspect('equal', adjustable='box')

    return Lpath,distx


def build_all_connecting_paths(bdict,pins_all,ant_feeds,Npb):
    
    NLd= bdict['NLd']
    Ncon= len(NLd)
    
    Lpathlist=[]
    cumdistlist=[]
    cumdistloclist=[]
        
    for i in range(Ncon):
        conx= bdict['NLd'][i]
        Npieces= len(conx)
        Lpathacc= np.zeros((0,3))
        distperroute= 0
        for j in range(Npieces):
            if (Npieces==1):
                pad_loc1= pins_all[conx[j][0],:]
                pad_loc2= ant_feeds[conx[j][2],:]
                concurve= conx[0][1]
                if (concurve=='co'):
                    Lpath,distx= build_curve_cos('y','y',pad_loc1,pad_loc2,Npb) 
                elif (concurve=='sl'):
                    Lpath,distx= build_curve_strline('y','y',pad_loc1,pad_loc2,Npb)
                elif (concurve=='ci'):
                    Lpath,distx= build_curve_semicirc('y','y',pad_loc1,pad_loc2,Npb)
                Lpathacc= np.copy(Lpath)
            else:
                if (j==0):                
                    pad_loc1= pins_all[conx[j][0],:]
                    pad_loc2= bdict['INp'][conx[j][2],:]
                    concurve= conx[j][1]
                    if (concurve=='co'):
                        Lpath,distx= build_curve_cos('y','y',pad_loc1,pad_loc2,Npb) 
                    elif (concurve=='sl'):
                        Lpath,distx= build_curve_strline('y','y',pad_loc1,pad_loc2,Npb)
                    elif (concurve=='ci'):
                        Lpath,distx= build_curve_semicirc('y','y',pad_loc1,pad_loc2,Npb)
                elif ((j>=1)&(j<=(Npieces-2))):
                    pad_loc1= bdict['INp'][conx[j][0],:]
                    pad_loc2= bdict['INp'][conx[j][2],:]
                    concurve= conx[j][1]
                    if (concurve=='co'):
                        Lpath,distx= build_curve_cos('y','y',pad_loc1,pad_loc2,Npb) 
                    elif (concurve=='sl'):
                        Lpath,distx= build_curve_strline('y','y',pad_loc1,pad_loc2,Npb)
                    elif (concurve=='ci'):
                        Lpath,distx= build_curve_semicirc('y','y',pad_loc1,pad_loc2,Npb)
                elif (j==(Npieces-1)):
                    pad_loc1= bdict['INp'][conx[j][0],:]
                    pad_loc2= ant_feeds[conx[j][2],:]
                    concurve= conx[j][1]
                    if (concurve=='co'):
                        Lpath,distx= build_curve_cos('y','y',pad_loc1,pad_loc2,Npb) 
                    elif (concurve=='sl'):
                        Lpath,distx= build_curve_strline('y','y',pad_loc1,pad_loc2,Npb)
                    elif (concurve=='ci'):
                        Lpath,distx= build_curve_semicirc('y','y',pad_loc1,pad_loc2,Npb)    
                if (j==0):
                    Lpathacc= np.vstack((Lpathacc,Lpath))
                else:
                    Lpathacc= np.vstack((Lpathacc,Lpath[1:,:]))                
            distperroute= distperroute+distx[-1]
        Lpathlist.append(Lpathacc)
        cumdistloclist.append(pad_loc2)
        cumdistlist.append(distperroute)

    if (1):
        plt.figure(1)
        colx,symx= sts_matplotlib.set_good_colors_markers()
        for j in range(len(Lpathlist)):
            plt.plot(Lpathlist[j][:,0],Lpathlist[j][:,1],c=colx[j],lw=2,alpha=1)
    return Lpathlist,cumdistlist,cumdistloclist


def build_all_connecting_paths_retired(bdict,pins_all,ant_feeds,Npb): # functional but does not return total path length (01/09/2019)
    
    NLd= bdict['NLd']
    Ncon= len(NLd)
    
    Lpathlist=[]
    cumdistlist=[]
    
    for i in range(Ncon):
        conx= bdict['NLd'][i]
        Npieces= len(conx)
        Lpathacc= np.zeros((0,3))
        for j in range(Npieces):
            if (Npieces==1):
                pad_loc1= pins_all[conx[j][0],:]
                pad_loc2= ant_feeds[conx[j][2],:]
                concurve= conx[0][1]
                if (concurve=='co'):
                    Lpath,distx= build_curve_cos('y','y',pad_loc1,pad_loc2,Npb) 
                elif (concurve=='sl'):
                    Lpath,distx= build_curve_strline('y','y',pad_loc1,pad_loc2,Npb)
                elif (concurve=='ci'):
                    Lpath,distx= build_curve_semicirc('y','y',pad_loc1,pad_loc2,Npb)
                Lpathacc= np.copy(Lpath)
            else:
                if (j==0):                
                    pad_loc1= pins_all[conx[j][0],:]
                    pad_loc2= bdict['INp'][conx[j][2],:]
                    concurve= conx[j][1]
                    if (concurve=='co'):
                        Lpath,distx= build_curve_cos('y','y',pad_loc1,pad_loc2,Npb) 
                    elif (concurve=='sl'):
                        Lpath,distx= build_curve_strline('y','y',pad_loc1,pad_loc2,Npb)
                    elif (concurve=='ci'):
                        Lpath,distx= build_curve_semicirc('y','y',pad_loc1,pad_loc2,Npb)
                elif ((j>=1)&(j<=(Npieces-2))):
                    pad_loc1= bdict['INp'][conx[j][0],:]
                    pad_loc2= bdict['INp'][conx[j][2],:]
                    concurve= conx[j][1]
                    if (concurve=='co'):
                        Lpath,distx= build_curve_cos('y','y',pad_loc1,pad_loc2,Npb) 
                    elif (concurve=='sl'):
                        Lpath,distx= build_curve_strline('y','y',pad_loc1,pad_loc2,Npb)
                    elif (concurve=='ci'):
                        Lpath,distx= build_curve_semicirc('y','y',pad_loc1,pad_loc2,Npb)
                elif (j==(Npieces-1)):
                    pad_loc1= bdict['INp'][conx[j][0],:]
                    pad_loc2= ant_feeds[conx[j][2],:]
                    concurve= conx[j][1]
                    if (concurve=='co'):
                        Lpath,distx= build_curve_cos('y','y',pad_loc1,pad_loc2,Npb) 
                    elif (concurve=='sl'):
                        Lpath,distx= build_curve_strline('y','y',pad_loc1,pad_loc2,Npb)
                    elif (concurve=='ci'):
                        Lpath,distx= build_curve_semicirc('y','y',pad_loc1,pad_loc2,Npb)    
                if (j==0):
                    Lpathacc= np.vstack((Lpathacc,Lpath))
                else:
                    Lpathacc= np.vstack((Lpathacc,Lpath[1:,:]))                
        Lpathlist.append(Lpathacc)

    if (1):
        plt.figure(1)
        colx,symx= sts_matplotlib.set_good_colors_markers()
        for j in range(len(Lpathlist)):
            plt.plot(Lpathlist[j][:,0],Lpathlist[j][:,1],c=colx[j],lw=2,alpha=1)
    return Lpathlist


def path_to_trace(Lpath,trackp):
    
    un= np.array([0,0,1])
    
    pdif= np.diff(Lpath,axis=0) # difference vector
    pdifn= pdif/np.linalg.norm(pdif,axis=1)[:,None]
    pdifnf= np.vstack((np.round(pdifn[0,:]),pdifn))
    pdifnf[-1,:]= np.round(pdifnf[-1,:])
    
    pathn= np.cross(un,pdifnf)
    
    pathx= pathn[:,:,None]*trackp[None,None,:]
    
    c1= Lpath+pathx[:,:,0]
    c2= Lpath+pathx[:,:,1]
    
    ctot= np.vstack((c1,c2[-1,:],np.flipud(c2)[1:,:],c1[0,:]))

    return ctot


def path_to_viapath(Lpath,trackp):
    
    un= np.array([0,0,1])
    
    pdif= np.diff(Lpath,axis=0) # difference vector
    pdifn= pdif/np.linalg.norm(pdif,axis=1)[:,None]
    pdifnf= np.vstack((np.round(pdifn[0,:]),pdifn))
    pdifnf[-1,:]= np.round(pdifnf[-1,:])
    
    pathn= np.cross(un,pdifnf)
    
    pathx= pathn[:,:,None]*trackp[None,None,:]
    
    c1= Lpath+pathx[:,:,0]
    c2= Lpath+pathx[:,:,1]
    c3= Lpath+pathx[:,:,2]
    c4= Lpath+pathx[:,:,3]
        
    return c1,c2,c3,c4


def viapath_to_via(Lpath,bdict,key):

    Ldelta=np.diff(Lpath,axis=0)
    distx= np.cumsum(np.append(0,np.linalg.norm(Ldelta,axis=1)))
            
    f = interpolate.interp1d(distx,Lpath[:,0:2],axis=0,kind='cubic',fill_value='extrapolate')
    
    viag= (bdict['VIs']+bdict['VIp'])
    
    Nvias= np.floor(distx[-1]/viag).astype('int')

    if (key=='inner'):    
        disttarget= np.linspace(0,distx[-1],Nvias+1)
    elif (key=='outer'):
        disttarget= np.linspace(0,distx[-1],Nvias+1)+(0.5*distx[-1]/Nvias)
        disttarget= disttarget[0:Nvias]
        
    vloc= f(disttarget)
    
    return vloc


def build_all_path_to_trace(Lpathlist,bdict):

    N= len(Lpathlist)
    
    tracklist=np.array([ [-bdict['TRw'][1]/2-bdict['TRs'][0]-bdict['TRw'][0],-bdict['TRw'][1]/2-bdict['TRs'][0]], [-bdict['TRw'][1]/2,bdict['TRw'][1]/2], [bdict['TRw'][1]/2+bdict['TRs'][1],bdict['TRw'][1]/2+bdict['TRs'][1]+bdict['TRw'][2] ] ])
    
    gndpoly= []
    sigpoly= []
    
    for i in range(N):
        for j in range(3):
            trackp= tracklist[j,:]
            ctot= path_to_trace(Lpathlist[i],trackp)
            if (j==1):
                sigpoly.append(ctot)
            else:
                gndpoly.append(ctot)                    

    return sigpoly,gndpoly


def create_via_circle(bdict):

    R= bdict['VIp']/2
    theta= np.linspace(0,2*np.pi,17) 

    x= R*np.cos(theta)       
    y= R*np.sin(theta) 

    viacircle= np.vstack((x,y)).T      
        
    return viacircle


def create_generic_circle(dia):

    R= dia/2
    theta= np.linspace(0,2*np.pi,65) 

    x= R*np.cos(theta)       
    y= R*np.sin(theta) 

    viacircle= np.vstack((x,y)).T      
        
    return viacircle


def create_all_vias(Lpathlist,bdict):

    viacircle= create_via_circle(bdict)
    
    p1=-bdict['TRw'][1]/2-bdict['TRs'][0]-bdict['VIp']/2 # inside -
    p2= bdict['TRw'][1]/2+bdict['TRs'][0]+bdict['VIp']/2 # inside +
    p3=-bdict['TRw'][1]/2-bdict['TRs'][0]-bdict['VIp']/2-bdict['VIp']/np.sqrt(2) # inside - next row
    p4= bdict['TRw'][1]/2+bdict['TRs'][0]+bdict['VIp']/2+bdict['VIp']/np.sqrt(2) # inside + next row
    
    trackp= np.array([p1,p2,p3,p4])
            
    vtype=['inner','inner','outer','outer']
        
    N= len(Lpathlist)

    vloclist=[]
    viapoly=[]
    for i in range(N):
        c1,c2,c3,c4= path_to_viapath(Lpathlist[i],trackp)
        callx= [c1,c2,c3,c4]
        for j in range(2):
            vloc= viapath_to_via(callx[j],bdict,vtype[j])
            vloclist.append(vloc)
            for k in range(vloc.shape[0]):            
                viapoly.append(vloc[k,:]+viacircle)
    
    return viapoly,vloclist


def multiple_poly_to_gdstext(polyx,bdict,streamname,fname):

    mainheader= 'HEADER 600\n'+ 'BGNLIB 11/28/2018 11:51:03 11/28/2018 11:51:03\n'+'LIBNAME LIB\n'+'UNITS 1 1e-006\n\n'+ 'BGNSTR 11/28/2018 11:51:03 11/28/2018 11:51:03\n'+ 'STRNAME '+streamname+'\n\n'

#    polyheader= 'BOUNDARY\n'+ 'LAYER 5\n'+ 'DATATYPE 0\n' + 'XY '       
    polyfooter= 'ENDEL\n'

    mainfooter= 'ENDSTR\n'+ 'ENDLIB\n'

    Nseg= len(polyx)

    strall=''
        
    for k in range(Nseg):
        poly= polyx[k]
        N= len(poly)
        
        for i in range(N):
            poly_offset= bdict['VIo']+poly[i][:,0:2]
            polyint= np.round(poly_offset*1e3).astype('int')        
            M= polyint.shape[0]        
            straccum= populate_layer_name(k+1)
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

def populate_layer_name(no):
    
    polyheader= 'BOUNDARY\n'+ 'LAYER '+str(no)+'\n'+ 'DATATYPE 0\n' + 'XY '
    
    return polyheader       


def via_loc_to_file(vloclist,bdict,fname):
    
    N= len(vloclist)
    
    totstring= ''
    
    for i in range(N):
        vias= vloclist[i]
        Nrows= vias.shape[0]
        for j in range(Nrows):
            vialine= populate_via_location( (vias[j,:]+bdict['VIASo'])*bdict['FLi'] )
            totstring= totstring+vialine
            
    xname= fname+'.txt'
    f = open(xname,"w")
    f.write(totstring)
    f.close()
    
    return


def ant_phase_center_to_file(ant_phase_center,fname):

    np.savetxt(fname,ant_phase_center,fmt='%9.4f')
    
    return


def ant_phase_center_to_file_beta(ant_phase_center,label,fname):
    
    N= ant_phase_center.shape[0]
    
    lineacc=''
    
    for i in range(N):        
        linex= "{0:9.5f}".format(ant_phase_center[i,0])+' '+"{0:9.5f}".format(ant_phase_center[i,0])+' '+label[i]+'\n'
        lineacc= lineacc+linex

    f = open(fname,"w")
    f.write(lineacc)
    f.close()
                    
    return


def mimo_to_file(ant_phase_center,bdict,fname):

# parse & group TX & RX antennas seperately:

    N= ant_phase_center.shape[0]
    
    TX_xy=[]
    TX_name=[]
    
    RX_xy=[]
    RX_name=[]
    
    for i in range(N):
        if ('TX' in bdict['ANname'][i]):
            TX_xy.append(ant_phase_center[i,:])
            TX_name.append(bdict['ANname'][i])
        elif ('RX' in bdict['ANname'][i]):
            RX_xy.append(ant_phase_center[i,:])
            RX_name.append(bdict['ANname'][i])
    
    TX_xyn= np.array(TX_xy)
    RX_xyn= np.array(RX_xy)
    
    Ntx= TX_xyn.shape[0]
    Nrx= RX_xyn.shape[0]
    
    
    TXRX_xya= np.zeros((0,2))
    TXRX_name= []
    
    for i in range(Ntx):
        TXRX_xya= np.vstack((TXRX_xya,TX_xyn[i,:]+RX_xyn))
        for j in range(Nrx):
            TXRX_name.append(TX_name[i]+' X '+RX_name[j])

    N= TXRX_xya.shape[0]
    
    lineacc=''
    
    for i in range(N):        
        linex= "{0:9.5f}".format(TXRX_xya[i,0])+' '+"{0:9.5f}".format(TXRX_xya[i,0])+' '+TXRX_name[i]+'\n'
        lineacc= lineacc+linex

    f = open(fname,"w")
    f.write(lineacc)
    f.close()

    viacircle= create_via_circle(bdict)

    mimo_center_poly=[]
    
    for i in range(TXRX_xya.shape[0]):
        mimo_center_poly.append(TXRX_xya[i,:]+viacircle)
    
    return TXRX_xya,TXRX_name,mimo_center_poly          
    

def populate_via_location(vialoc):
    
    vialine= '(via micro (at '+str(vialoc[0].round(5))+' '+str(vialoc[1].round(5))+') (size 0.3048) (drill 0.1524) (layers Front.cu inner1.cu) (net 4))\n'
    
    return vialine       


def multiple_poly_to_kicadmod(polyx,bdict,modname,flip_vec,padn,padl):

    Nseg= len(polyx)

    Cpoly= ''
        
    for k in range(Nseg):
        poly= polyx[k]
        N= len(poly)
                
        for i in range(N):
            C= sts_curves.create_points_to_msklist_turbo(poly[i][:,0:2]+bdict['VIo'],flip_vec)        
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
        C= sts_curves.create_pad(padl[i,:],padn[i])
        Pstri=Pstri+C
    
    Tot_string= header+Cpoly+Pstri+')'
    
    fname= modname+'.kicad_mod'
    f = open(fname,"w")
    f.write(Tot_string)
    f.close()

    return

