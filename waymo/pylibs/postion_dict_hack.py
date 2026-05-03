# -*- coding: utf-8 -*-
"""
Created on Tue Mar 26 17:42:19 2019

@author: User
"""
import numpy as np

def create_pos_commands(ang,azel):
    
    sf_el= 1600
    sf_az= 2000
    bitlen= 6
    
    if (azel=='az'):
        angr= np.round(ang*sf_az).astype('int')
    elif (azel=='el'):
        angr= np.round(ang*sf_el).astype('int')

    anghex= hex(angr)
    anghex_valid= anghex[2:]
    n= len(anghex_valid)
    hexword= (bitlen-n)*'0'+anghex_valid
    
    w1= int('0x'+hexword[0:2],base=16)
    w2= int('0x'+hexword[2:4],base=16)
    w3= int('0x'+hexword[4:6],base=16)
    
    w1s= str(w1)
    w2s= str(w2)
    w3s= str(w3)
    
    wall= w1s+', '+w2s+', '+w3s+', '
    
    return wall           


        
Amax= 90

Alist= np.linspace(-Amax,Amax,2*Amax+1)

azel='az'
commx=''

for a in Alist:
    if (a!=0):            
        if (a>0):            
            wall= create_pos_commands(+a,azel)
            astring= str(np.round(+a,1))
            bstring= (4-len(astring))*'0'+astring
            commx=commx+'posdict[\'azp'+ bstring  +'\']=bytes([19, '+ wall +'125, 0, 0, 0, 125, 0, 0])\n'
        else:
            wall= create_pos_commands(-a,azel)
            astring= str(np.round(-a,1))
            bstring= (4-len(astring))*'0'+astring
            commx=commx+'posdict[\'azm'+ bstring  +'\']=bytes([19, '+ wall +'175, 0, 0, 0, 125, 0, 0])\n'

f = open('azdict',"w")
f.write(commx)
f.close()

print(commx)
print()

azel='el'
commx=''

for a in Alist:
    if (a!=0):            
        if (a>0):            
            wall= create_pos_commands(+a,azel)
            astring= str(np.round(+a,1))
            bstring= (4-len(astring))*'0'+astring
            commx=commx+'posdict[\'elp'+ bstring  +'\']=bytes([19, 0, 0, 0, 125,  '+ wall + ' 125, 0, 0])\n'
        else:
            wall= create_pos_commands(-a,azel)
            astring= str(np.round(-a,1))
            bstring= (4-len(astring))*'0'+astring
            commx=commx+'posdict[\'elm'+ bstring  +'\']=bytes([19, 0, 0, 0, 125,  '+ wall + ' 175, 0, 0])\n'


f = open('eldict',"w")
f.write(commx)
f.close()

print(commx)

                