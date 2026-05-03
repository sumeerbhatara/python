# -*- coding: utf-8 -*-
"""
Created on Wed Mar 14 12:13:53 2018

@author: Apu
"""
import bitstring
import numpy as np
from pylibs import sts_logic

def convert_numpy_to_IEEE754_hex(x,fname):

    N= x.shape
    
    if (len(N)==1):
        x= np.reshape(x,(-1,1))
        N= x.shape        
    
    sfull=''
    
    for i in range(N[0]):
        sline= ''
        for j in range(N[1]):
            f1 = bitstring.BitArray(float=x[i,j], length=32)
            s= hex(int(f1.bin, 2))[2:] # removed 0x as per Naseem
            sline= sline+s+','
        slbreak= sline[:-1]+'\n'
        sfull = sfull+slbreak
    
    f = open(fname,"w")
    f.write(sfull)
    f.close()

    return


def convert_numpy_to_IEEE754_hex_hybrid(x):

    N= x.shape
    
    if (len(N)==1):
        x= np.reshape(x,(-1,1))
        N= x.shape        
    
    sfull=''
    
    for i in range(N[0]):
        sline= ''
        for j in range(N[1]):
            f1 = bitstring.BitArray(float=x[i,j], length=32)
            s= hex(int(f1.bin, 2))[2:] # removed 0x as per Naseem
            sline= sline+s+','
        slbreak= sline[:-1]+'\n'
        sfull = sfull+slbreak
    
    return sfull.split()


def convert_numpy_to_fixedpoint(x,fname,Nbits):

    N= x.shape
    
    if (len(N)==1):
        x= np.reshape(x,(-1,1))
        N= x.shape        
    
    sfull=''
    
    for i in range(N[0]):
        sline= ''
        for j in range(N[1]):
            f1 = bitstring.BitArray(int=x[i,j], length=Nbits)
            s= hex(int(f1.bin, 2))[2:]
            sline= sline+s+','
        slbreak= sline[:-1]+'\n'
        sfull = sfull+slbreak
    
    f = open(fname,"w")
    f.write(sfull)
    f.close()

    return

def convert_numpy_to_fixedpointMdotN_twosc(data,M,N,fname):
    
    No= data.size
    
    fullw=''
    for i in range(No):
        num= data[i]
        numb,numh= convert_decimal_to_fp_twoc(num,M,N)
        fullw= fullw+str(i)+'\t'+numb+'\t'+numh+'\n'

    f = open(fname,"w")
    f.write(fullw)
    f.close()

    return fullw


def convert_decimal_to_fp_twoc(numx,m,n):
    
    num= np.abs(numx)
    numi= np.floor(num).astype('int')
    numf= num-numi
    
    numfi= np.round(2**(2*n)*numf).astype('int')

    numfis= bin(numfi)[2:]
    numiis=  bin(numi)[2:]
            
    frac= '0'*(2*n-len(numfis))+numfis
    intx= '0'*(m-len(numiis))+numiis
    
    totn= intx+'.'+frac[0:n]

    xnum= np.array(list(map(int,intx+frac[0:n])))
    
    if (numx<0):    
        totx= sts_logic.add2numbase(np.abs(1-xnum),np.array([1]))
        tots= ''.join(totx.astype(str))    
        totn= tots[-n-m:-n]+'.'+tots[-n:]

    toth= convert_fixp_2_hex(totn)

    return totn,toth


def convert_fixp_2_hex(totn):

    inx= totn.index('.')
    
    fhex= hex(int(totn[inx+1:],2))[2:]
    ihex= hex(int(totn[0:inx],2))[2:]
    
    toth= ihex+'.'+fhex
    
    return toth
    