# -*- coding: utf-8 -*-
"""
Created on Sat Nov 18 17:16:12 2017

@author: Apu
"""

import numpy as np

def create_series_comp(Ze):
    
    N= Ze.size
    T= np.zeros((2,2,N)).astype('complex64')
    
    T[0,0,:]= 1
    T[0,1,:]= Ze
    T[1,0,:]= 0
    T[1,1,:]= 1
        
    return T

def create_shunt_comp(Ye):
    
    N= Ye.size

    T= np.zeros((2,2,N)).astype('complex64')
    
    T[0,0,:]= 1
    T[0,1,:]= 0
    T[1,0,:]= Ye
    T[1,1,:]= 1
        
    return T

def create_tline_comp(Gamma,L,Zo):

    N= Gamma.size
    T= np.zeros((2,2,N)).astype('complex64')

    T[0,0,:]= np.cosh(Gamma*L)
    T[0,1,:]= np.sinh(Gamma*L)*Zo
    T[1,0,:]= np.sinh(Gamma*L)/Zo
    T[1,1,:]= np.cosh(Gamma*L)

    return T

def cascade_abcd(A,B):
    
    C=np.einsum('ijp,jkp->ikp', A, B)
    
    return C

def StoZ(S,Zo):
    
    Z= np.zeros_like(S)
        
    s1221= S[0,1,:]*S[1,0,:]
    den= (1-S[0,0,:]) * (1-S[1,1,:]) - s1221
    
    num11= (1+S[0,0,:]) * (1-S[1,1,:]) + s1221
    num12= 2*S[0,1,:]
    num21= 2*S[1,0,:]
    num22= (1-S[0,0,:]) * (1+S[1,1,:]) + s1221
    
    Z[0,0,:]= num11/den
    Z[0,1,:]= num12/den
    Z[1,0,:]= num21/den
    Z[1,1,:]= num22/den
            
    return Z


def StoT(S,Zo):
# ---ZL---|---ZR---
#         ZS
        
    Z= StoZ(S,Zo)
    
    ZL= Z[0,0,:]-Z[0,1,:]
    ZR= Z[1,1,:]-Z[0,1,:]
    ZS= Z[0,1,:]
        
    return ZL,ZR,ZS


def StoA(S,Zo):
# Pozar Table 4.2, Page 192, Ed. 4th
    
    A= np.zeros_like(S)
        
    a1ps11= 1+S[0,0,:]
    a1ms11= 1-S[0,0,:]
    a1ps22= 1+S[1,1,:]
    a1ms22= 1-S[1,1,:]
    s1221= S[0,1,:]*S[1,0,:]    
    
    A[0,0,:]=      (a1ps11*a1ms22+s1221) / (2*S[1,0,:])
    A[0,1,:]= Zo * (a1ps11*a1ps22-s1221) / (2*S[1,0,:])
    A[1,0,:]= Zo * (a1ms11*a1ms22-s1221) / (2*S[1,0,:])
    A[1,1,:]=      (a1ms11*a1ps22+s1221) / (2*S[1,0,:])
        
    return A

    
def cascade_abcd_beta(A,B):
    
    C= np.zeros_like(A,dtype='complex64')
    
    C[0,0,:]= A[0,0,:]*B[0,0,:]+A[0,1,:]*B[1,0,:]
    C[0,1,:]= A[0,0,:]*B[0,1,:]+A[0,1,:]*B[1,1,:]
    C[1,0,:]= A[1,0,:]*B[0,0,:]+A[1,1,:]*B[1,0,:]
    C[1,1,:]= A[1,0,:]*B[0,1,:]+A[1,1,:]*B[1,1,:]
    
    return C


def Z0_microstrip_retired(w, t, h, er):
    # This function is used to calculate the impedance of a finite thickness microstrip
    # The function is accurate when 1<er<=16, 0.25<=w/h<=6
    # w microstrip width
    # t microstrip thickness
    # h dielectric thickness
    # er dielectric permittivity
    e0 = 8.854e-12
    mu0 = 4*np.pi*1e-7
    
    if (1.0*w/h <= 1):
        yita = 0.02*(er - 1)*(1-1.0*w/h)**2
    elif (1.0*w/h > 1):
        yita = 0
    
    if (1.0*w/h <= 1/np.pi/2):
        we = w + 0.398*t*(1+np.log(4*np.pi*w/t))
    elif (1.0*w/h > 1/np.pi/2):
        we = w + 0.398*t*(1+np.log(2.0*h/t))
    
    eff = 0.5*(er+1) + 0.5*(er-1)*(1+12.0*h/we)**(-0.5) + yita - 0.217*(er-1)*t/np.sqrt(we*h)
    print(eff)
    
    if (1.0*we/h <=1):
        Ca = 2*np.pi*e0 /np.log(8.0*h/we + 1.0*we/4/h)
    elif (1.0*we/h > 1):
        Ca = e0*(1.0*we/h + 1.393 + 0.667*np.log(1.0*we/h + 1.444))
        
    Zo = np.sqrt(e0*mu0/eff)/Ca
        
    return eff,Zo


def funz(x):
    T= 6+(2*np.pi-6)*np.exp(-(30.666/x)**0.7528)    
    return T


def funa(x):    
    C1= (x**4 + (x/52)**2)/(x**4+0.432)
    C2= 1+(x/18.1)**3
    T= 1+(1/49.0)*np.log(C1)+(1/18.7)*np.log(C2)    
    return T


def funb(x):
    T= 0.564 * ((x-0.9)/(x+3))**0.053     
    return T


def Z0_microstrip(w, t, h, er):
#   Hammerstead & Jensen
    
    eta= 120*np.pi
    u=w/h    

    tn= t/h
    
    du1= (tn/np.pi)*np.log(1 + (4*np.exp(1))/(tn/np.tanh(np.sqrt(6.517*u))**2) )
    dur= 0.5*du1*(1+1/np.cosh(np.sqrt(er-1)))
    
    u1= u + du1
    ur= u + dur 

    Zo01_ur= (eta/(2*np.pi)) * np.log( funz(ur)/ur + np.sqrt(1+(2/ur)**2) )
    Zo01_u1= (eta/(2*np.pi)) * np.log( funz(u1)/u1 + np.sqrt(1+(2/u1)**2) )
    
    effp= ((er+1)/2) + ((er-1)/2) * (1+(10/ur))**(-funa(ur)*funb(er))
    eff= effp*(Zo01_u1/Zo01_ur)**2
    
    Zo= Zo01_ur/np.sqrt(eff)
    
           
    return eff,Zo


def beta_microstrip(freq,eff):
    c=3e8
    lamo= c/freq
    lamg= lamo/np.sqrt(eff)    
    betag= 2*np.pi/lamg     

    return betag


def ms_loss(w,h,t,losst,epsr,omega,Zo,eff,betag,eta):

#   Dielectric loss
    
    mu= 4*np.pi*1e-7
    
    p= 1.08

    s1= (w/h)**p
    s2= (1/np.log(8*h/w+1)-0.125*(w/h))*np.pi
    s3= (s1+s2**p)**(1/p)
    scfact= 1j*omega*losst*epsr    
    G= scfact*s3
    
    alpha_d= G*Zo/2

#   Conductive loss

    c=3e8
    q=5
    k=30
    ko= omega/c

    sd= np.sqrt(2/(omega*eta*mu))
    
    alphat= np.sqrt(betag**2-ko**2)
    
    lfact= np.exp(-alphat*k*2*np.pi*h)
    
    s0= 1/(t*w)**q
    s1= (1/w)+1/(w+2*np.pi*h*lfact)
    s2= (s1/sd)**q
    s3= (s0+s2)**(1/p)
    R= s3/eta

    alpha_c= R/(2*Zo)    
    
    return alpha_d,alpha_c
    
def comp_ms_patch_gjb(W,L,h,fo,lamo):
    
    ko= 2*np.pi/lamo        
    G= W/(120*lamo)*(1-(1/24.0)*(ko*h)**2)
    B= W/(120*lamo)*(1-0.636*np.log(ko*h))
    Y= G+1j*B

    return Y    


                