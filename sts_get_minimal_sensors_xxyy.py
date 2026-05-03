# -*- coding: utf-8 -*-
"""
Created on Fri Sep 20 22:35:30 2019

@author: User
"""

def sts_get_minimal_sensors():
    
    txlist= np.array([0,2,4,5,6,7,8,9,10,11,12]) # az list
    rxlist1= np.array([15,14,13,12])
    rxlist2= np.array([7,6,5,4])
    
    Nrx= 16
    
    ########################################
    # creating relevant maximum az array
    ########################################
    
    mimoaz1= np.zeros(0,dtype='int')
    mimoaz2= np.zeros(0,dtype='int')
    
    for p in txlist:
        mimo1= p*Nrx+rxlist1
        mimo2= p*Nrx+rxlist2
        mimoaz1= np.hstack((mimoaz1,mimo1))
        mimoaz2= np.hstack((mimoaz2,mimo2))
    
    mimo_list_az= np.hstack((mimoaz1,mimoaz2[-30:])) # total az array
    
    ########################################
    # creating relevant maximum tilted array
    ########################################
    
    txlist= np.array([3,1,0]) # az list
    rxlist1= np.array([11,10,9,8])
    rxlist2= np.array([3,2,1,0])
    
    mimoel1= np.zeros(0,dtype='int')
    mimoel2= np.zeros(0,dtype='int')
    
    for p in txlist:
        mimo1= p*Nrx+rxlist1
        mimo2= p*Nrx+rxlist2
        mimoel1= np.hstack((mimoel1,mimo1))
        mimoel2= np.hstack((mimoel2,mimo2))
    
    ########################################
    # complete list
    ########################################
    
    array_index_full= np.hstack((mimo_list_az,mimoel1,mimoel2))
    array_index_partial= np.hstack((mimo_list_az,mimoel1))
    
    return array_index_full,array_index_partial
