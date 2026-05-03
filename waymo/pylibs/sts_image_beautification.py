# -*- coding: utf-8 -*-
"""
Created on Sun Nov 12 18:50:25 2017

@author: Apu
"""

import numpy as np
import cv2 as cv

def color_companding(x,xo,gain):

    xn= (x-xo)*2
    y= np.tanh(gain*xn)

    ymin= np.tanh(gain*(0-xo)*2)
        
    yn= y-ymin
    
    f= yn/np.amax(yn)
    
    return f


def mask_filter(k,dstep,res):

    if ((k>=149)&(k<=221)):
        kexcess= (k-149)//3
        xerase_a= 30
        xerase_b= 60*2
        yerase_a= 0
        yerase_b= 25+np.round(kexcess*dstep/res).astype('int')
        yerase_max= yerase_b 
        lmat=np.array([xerase_a,xerase_b,yerase_a,yerase_b])    
    elif (k>221):
        yerase_max= 25+np.round(((221-149)//3)*dstep/res).astype('int')
        kexcess= (k-221)//3
        xerase_a= 30
        xerase_b= 60*2
        yerase_a= np.round(kexcess*dstep/res).astype('int')
        yerase_b= yerase_a+yerase_max
        lmat=np.array([xerase_a,xerase_b,yerase_a,yerase_b])
    else:
        lmat= np.array([])

    return lmat
