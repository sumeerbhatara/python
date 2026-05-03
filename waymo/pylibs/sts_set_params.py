# -*- coding: utf-8 -*-
"""
Created on Sun Oct  8 16:16:56 2017

@author: Apu
"""

import numpy as np
from pylibs import sts_cad_modeling as sts_cad_modeling
import re
from pylibs import sts_vector as st

def read_control_file(fname,DictIn):
    """ Reads a given control file and update the input dictionary
    """

#   Read Control file to over-ride defaults:

    with open(fname) as myfile:
        container = myfile.read()
    
    content= re.sub('[ \t]+', ' ',container)
        
    p=[line for line in content.split('\n') if line.strip() != '']
    
    
    keyn= ['FRAME','ACTION', 'ANTENNA', 'RCS', 'MOTION', 'SOC', 'DETECTION']

    for inx in range(len(keyn)):    
        g1=[p.index(i) for i in p if 'BEGIN_'+keyn[inx] in i]
        g2=[p.index(i) for i in p if 'END_'+keyn[inx] in i]
        if ((len(g1)!=0)&(len(g2)!=0)):
            pant= p[g1[0]+1:g2[0]]
            
            pantf= [word for word in pant if not word.startswith('#')]
            
            N= len(pantf)
            if (N!=0):
                for i in range(N):
                    pbroke= pantf[i].strip().split(':')
                    pclean= [re.sub(r'\s+', '',x) for x in pbroke]
                    DictIn[pclean[0]]= string_2_type(pclean[1])

    return


def string_2_type(p):
    
    chk_float= bool(re.search(('e\+|e-|e\d|\.\d'),p,re.I))
    chk_array= bool(re.search(',',p,re.I))
    chk_intno= bool(re.search(('\d+'),p,re.I))
    
    if chk_float:
        if chk_array:
            no= np.fromstring(p,dtype=float,sep=',')
        else:
            no= float(p)
    elif chk_intno:
        if chk_array:
            no= np.fromstring(p,dtype=int,sep=',')
        else:
            no= int(p)
    else:
        no= p

    return no



def compute_derived_parameters(DictIn):
    """ Computes derived parameters and add to dictionary
    """
    
#   Derived parameter calculations:

    DictIn['lamo']= DictIn['c']/DictIn['fo']
    DictIn['beta']= 2*np.pi/DictIn['lamo']
    DictIn['Su']= DictIn['BW']/DictIn['Tu']
    
    DictIn['Nt']= np.int(DictIn['fs']*DictIn['Tu'])
    DictIn['Nr']= np.int(DictIn['fs']*DictIn['Tr'])
    DictIn['Nv']= DictIn['Nt']-DictIn['Nr']
    
    inx= np.arange(DictIn['Nv'])
    DictIn['Twin']= (DictIn['Nv']-1)/DictIn['fs']
    
    freq= inx/DictIn['Twin']
    DictIn['dist']= freq[1]*(DictIn['c']/2)/DictIn['Su']
    
    DictIn['maxi']= np.int(DictIn['dmax']/DictIn['dist'])
        
    DictIn['eta']= 120*np.pi
    DictIn['cfact']= -1j*DictIn['beta']*DictIn['eta']/(4*np.pi)
    
#    GTo= DictIn['GT']-10*np.log10(DictIn['NTXSA'].prod())
#    GRo= DictIn['GR']-10*np.log10(DictIn['NRXSA'].prod())

    GTo= 0
    GRo= 0
    
    DictIn['ADCscale']= 2**DictIn['Nbits_ADC']
    
    DictIn['Nbits']= 2**DictIn['Nbits_ADC']-1
    
    FEi= 10**(DictIn['PT']/10)*1e-3*(10**(GTo/10))/(4*np.pi)
    FEr= 10**(GRo/10)*(DictIn['lamo']**2)/(4*np.pi)/(4*np.pi)
    DictIn['FEt']= np.sqrt(2*FEi*FEr*50)*(10**(DictIn['RXGain']/20))*DictIn['ADCscale']*10
    
#    DictIn['FEn']= 10**((-174+DictIn['CNF']+10*np.log10(DictIn['fs'])+DictIn['RXGain']+20*np.log10(DictIn['ADCscale'])-10)/20)

    CNF= DictIn['CNF']
    GBB= DictIn['RXGain']
    GADC= 20*np.log10(DictIn['ADCscale'])
    fs= DictIn['fs']
    L1= -174+CNF+GBB+GADC+10*np.log10(fs/2)
    L2= 10**((L1-10)/20)/np.sqrt(2)
    DictIn['FEn']= L2
                       
    DictIn['rcst_lin']= 10**(DictIn['rcst']/10)

#   Parameter to show the ADC output normalized to IV in dBm

    DictIn['ADC_dBFS_to_dBm_shift']= 20*np.log10(2**DictIn['Nbits_ADC'])+10

#   New parameters due to range OSR:
    
    Newpoints_Length= DictIn['Nt']*DictIn['range_OSR']
    NewDeltaf= DictIn['fs']/(Newpoints_Length-1)
    DictIn['NewBin_to_Range']= (DictIn['c']/(2*DictIn['Su']))*NewDeltaf
    DictIn['Newmaxi']= int(DictIn['dmax']/DictIn['NewBin_to_Range'])
    DictIn['inx_nf_ff']= np.round(DictIn['nf_ff_select']/DictIn['NewBin_to_Range']).astype('int')

    return 


def read_model_files(fname):

#   Read Control file to over-ride defaults:

    with open(fname) as myfile:
        container = myfile.read()
    
    content= re.sub('[ \t]+', ' ',container)
        
    p=[line for line in content.split('\n') if line.strip() != '']
    
#   Read and process model files:

    keyn= ['OBJECT']

    for inx in range(len(keyn)):    
        g1=[p.index(i) for i in p if 'BEGIN_'+keyn[inx] in i]
        g2=[p.index(i) for i in p if 'END_'+keyn[inx] in i]
        pant= p[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')]        
    
    obj_dict= read_set_objects(pantf)

    return obj_dict


def read_set_objects(pantf):

    N= len(pantf)
    
    obj_dict={}
    
    impar = []
    oname = []
    fname = []
    
    for i in range(N):
        p= pantf[i].strip().split()
        impar.append(float(p[2]))
        oname.append(p[0])
        fname.append(p[1])

    imp= np.asarray(impar)
        
    for i in range(N):
        verts, faces= sts_cad_modeling.read_off(fname[i])
        obj_dict[oname[i]]=[verts,faces,imp[i]]
        
    return obj_dict


def read_scene_files(fname,obj_dict):
    
#   Read Control file to over-ride defaults:

    with open(fname) as myfile:
        container = myfile.read()
    
    content= re.sub('[ \t]+', ' ',container)
        
    pat=[line for line in content.split('\n') if line.strip() != '']
    
#   Read and process model files:

    keyn= ['SCENE_AUTOMOTIVE','SCENE_DRONE','SCENE_SURVEILLANCE','SCENE_GESTURE','SCENE_ML']

    scene_dict= {}

    for inx in range(len(keyn)):    
        g1=[pat.index(i) for i in pat if 'BEGIN_'+keyn[inx] in i]
        g2=[pat.index(i) for i in pat if 'END_'+keyn[inx] in i]
        pant= pat[g1[0]+1:g2[0]]        
        pantf= [word for word in pant if not word.startswith('#')]        
    
#   Process scene data

        N= len(pantf)
            
        impar = []
        iname = []
        
        for i in range(N):
            p= pantf[i].strip().split()
            impar.append([float(s) for s in p[1:]])
            iname.append(p[0])
                
        imp= np.asarray(impar)
        
        PX= np.zeros((0,3),dtype='float')
        RX= np.zeros(0,dtype='float')
        FX= np.zeros((0,3),dtype='int')
        
        cumnop=0 
        
        for j in range(N):
            V= obj_dict[iname[j]][0]
            F= obj_dict[iname[j]][1]
            surfR= np.tile(obj_dict[iname[j]][2],F.shape[0])                 
            P= st.get_rotated_point_set(V,imp[j,0:3],imp[j,3:6])
            PX= np.vstack((PX,P))
            FX= np.vstack((FX,F+cumnop))
            RX= np.hstack((RX,surfR))
            cumnop= cumnop+V.shape[0]
    
        scene_dict[keyn[inx]]= [PX,FX,RX]
                
    return scene_dict


