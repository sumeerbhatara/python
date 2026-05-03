# -*- coding: utf-8 -*-
"""
Created on Mon Jun 18 15:47:11 2018

@author: Apu
"""
import matplotlib.pyplot as plt
import numpy as np
from pylibs import sts_matplotlib
from scipy import stats
import scipy.ndimage.filters as filters
import scipy.ndimage.morphology as morphology

from sklearn.cluster import DBSCAN # clustering tools


def break_pointCloud_bdscan(D,dist,minsa):

    db = DBSCAN(eps=dist, min_samples=minsa).fit(D)
    core_samples_mask = np.zeros_like(db.labels_, dtype=bool)
    core_samples_mask[db.core_sample_indices_] = True
    labels = db.labels_    
    n_clusters= len(set(labels)) - (1 if -1 in labels else 0)

    return n_clusters,labels

def classify_terrain_dynamic(PC,vself,n_clusters,labels):
    
    PC_terrain= np.zeros((1,6))
    PC_dthreat= np.zeros((1,6))
    PC_dpeacef= np.zeros((1,6))
        
    for i in range(n_clusters):
    
        dop_delta= 3
        
        inx= np.where(labels==(i))[0]
        PCe= PC[inx,:]
        doppler_quantized= np.round(PCe[:,-1]/1).astype('int')*1
        doppler_mod= stats.mode(doppler_quantized)[0][0]
        
        if (doppler_mod<(vself-dop_delta)):
            PC_dthreat= np.vstack((PC_dthreat,PCe))
        elif (doppler_mod>(vself+dop_delta)):
            PC_dpeacef= np.vstack((PC_dpeacef,PCe))
        elif (doppler_mod<=(vself+dop_delta))&(doppler_mod>=(vself-dop_delta)):
            PC_terrain= np.vstack((PC_terrain,PCe))

    return PC_terrain,PC_dthreat,PC_dpeacef


def show_unclusters(PC,pl_no):

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    plt.figure(pl_no)
    plt.plot(PC[:,0],PC[:,2],'m.')
    plt.axis('equal')
    plt.axis([-20,20,0,40]);
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid('on')        

    return


def show_clusters_with_mbr(n_clusters,labels,PC,xlim,ylim,pl_no):

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    plt.figure(pl_no)

    for i in range(n_clusters):
        inx= np.where(labels==(i))[0]
        PCe= PC[inx,:]
        plt.plot(PCe[:,0],PCe[:,2],'.',marker='.',c=colx[i])
        plt.axis('equal')
        try:
            rval,hull_points = minimum_bounding_rectangle(PCe[:,np.array([0,2])])
            plt.fill(rval[:,0], rval[:,1], alpha=0.4)
        except:
            print('unable to extarct rect for: ',i)
    plt.axis([xlim[0],xlim[1],ylim[0],ylim[1]]);
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid('on')        

    return


def show_clusters(n_clusters,labels,PC,pl_no):

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    plt.figure(pl_no)

    for i in range(n_clusters):
        inx= np.where(labels==(i))[0]
        PCe= PC[inx,:]
        plt.plot(PCe[:,0],PCe[:,2],'.',marker='.',c=colx[i])
        plt.axis('equal')
    plt.axis([-20,20,0,40]);
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid('on')        

    return


def show_clusters_with_labels(n_clusters,labels,PC,pl_no):

    fontx = {'family': 'serif',
            'color':  'black',
            'weight': 'normal',
            'size': 12,
            }

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    plt.figure(pl_no)

    for i in range(n_clusters):
        inx= np.where(labels==(i))[0]
        PCe= PC[inx,:]
        plt.plot(PCe[:,0],PCe[:,2],'.',marker='.',c=colx[i])
        cc= np.mean(PCe[:,np.array([0,2])],axis=0)        
        doppler_quantized= np.round(PCe[:,-1]/1).astype('int')*1
        doppler_mod= stats.mode(doppler_quantized)[0][0]
        plt.text(cc[0],cc[1],str(np.round(doppler_mod,1))+'Km/h', horizontalalignment='center',verticalalignment='center',bbox=dict(facecolor='orange', alpha=0.3),fontdict=fontx)
        plt.axis('equal')
    plt.axis([-20,20,0,40]);
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid('on')        

    return


def show_clusters_k(n_clusters,k,labels,PC,pl_no):

    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    plt.figure(pl_no)

    for i in range(n_clusters):
        inx= np.where(labels==(i))[0]
        PCe= PC[inx,:]
        plt.plot(PCe[:,0],PCe[:,2],'.',marker='.',c='y',alpha=0.4)
        plt.axis('equal')

    inx= np.where(labels==(k))[0]
    PCe= PC[inx,:]
    plt.plot(PCe[:,0],PCe[:,2],'.',marker='o',c='b',alpha=0.6)
    plt.axis('equal')

    plt.axis([-20,20,0,40]);
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid('on')        

    return


def group_same_index(indx,valus):
    import pandas as pd

    valus_group=[]
    
    if (indx.size==0):
        indx_uniq=np.array([])
    elif (indx.size==1):
        valus_group.append(indx)
        indx_uniq= pd.unique(indx)
    else:        
        start_inx=0        
        boundary_index= np.append(np.where(np.abs(np.diff(indx))>0)[0],indx.size)
        indx_uniq= np.unique(indx)                
        for i in range(indx_uniq.size):
            valus_group.append(valus[start_inx:boundary_index[i]+1])
            start_inx= boundary_index[i]+1
                
    return valus_group,indx


def group_same_index_unique(indx,valus):

    valus_group=[]
    
    if (indx.size==0):
        indx_uniq=np.array([])
    elif (indx.size==1):
        valus_group.append(indx)
        indx_uniq= np.unique(indx)
    else:        
        start_inx=0        
        boundary_index= np.append(np.where(np.abs(np.diff(indx))>0)[0],indx.size)
        indx_uniq= np.unique(indx)                
        for i in range(indx_uniq.size):
            valus_group.append(np.unique(valus[start_inx:boundary_index[i]+1]))
            start_inx= boundary_index[i]+1
                
    return valus_group,indx_uniq

from scipy.spatial import ConvexHull

def minimum_bounding_rectangle(points):
    """
    Find the smallest bounding rectangle for a set of points.
    Returns a set of points representing the corners of the bounding box.

    :param points: an nx2 matrix of coordinates
    :rval: an nx2 matrix of coordinates
    """
    from scipy.ndimage.interpolation import rotate
    pi2 = np.pi/2.

    # get the convex hull for the points
    hull_points = points[ConvexHull(points).vertices]

    # calculate edge angles
    edges = np.zeros((len(hull_points)-1, 2))
    edges = hull_points[1:] - hull_points[:-1]

    angles = np.zeros((len(edges)))
    angles = np.arctan2(edges[:, 1], edges[:, 0])

    angles = np.abs(np.mod(angles, pi2))
    angles = np.unique(angles)

    # find rotation matrices
    # XXX both work
    rotations = np.vstack([
        np.cos(angles),
        np.cos(angles-pi2),
        np.cos(angles+pi2),
        np.cos(angles)]).T
#     rotations = np.vstack([
#         np.cos(angles),
#         -np.sin(angles),
#         np.sin(angles),
#         np.cos(angles)]).T
    rotations = rotations.reshape((-1, 2, 2))

    # apply rotations to the hull
    rot_points = np.dot(rotations, hull_points.T)

    # find the bounding points
    min_x = np.nanmin(rot_points[:, 0], axis=1)
    max_x = np.nanmax(rot_points[:, 0], axis=1)
    min_y = np.nanmin(rot_points[:, 1], axis=1)
    max_y = np.nanmax(rot_points[:, 1], axis=1)

    # find the box with the best area
    areas = (max_x - min_x) * (max_y - min_y)
    best_idx = np.argmin(areas)

    # return the best box
    x1 = max_x[best_idx]
    x2 = min_x[best_idx]
    y1 = max_y[best_idx]
    y2 = min_y[best_idx]
    r = rotations[best_idx]

    rval = np.zeros((4, 2))
    rval[0] = np.dot([x1, y2], r)
    rval[1] = np.dot([x2, y2], r)
    rval[2] = np.dot([x2, y1], r)
    rval[3] = np.dot([x1, y1], r)

    return rval,hull_points


def detect_local_minima(arr):

    # https://stackoverflow.com/questions/3684484/peak-detection-in-a-2d-array/3689710#3689710
    """
    Takes an array and detects the troughs using the local maximum filter.
    Returns a boolean mask of the troughs (i.e. 1 when
    the pixel's value is the neighborhood maximum, 0 otherwise)
    """
    # define an connected neighborhood
    # http://www.scipy.org/doc/api_docs/SciPy.ndimage.morphology.html#generate_binary_structure
    neighborhood = morphology.generate_binary_structure(len(arr.shape),2)
    # apply the local minimum filter; all locations of minimum value 
    # in their neighborhood are set to 1
    # http://www.scipy.org/doc/api_docs/SciPy.ndimage.filters.html#minimum_filter
    local_min = (filters.minimum_filter(arr, footprint=neighborhood)==arr)
    # local_min is a mask that contains the peaks we are 
    # looking for, but also the background.
    # In order to isolate the peaks we must remove the background from the mask.
    # 
    # we create the mask of the background
    background = (arr==0)
    # 
    # a little technicality: we must erode the background in order to 
    # successfully subtract it from local_min, otherwise a line will 
    # appear along the background border (artifact of the local minimum filter)
    # http://www.scipy.org/doc/api_docs/SciPy.ndimage.morphology.html#binary_erosion
    eroded_background = morphology.binary_erosion(
        background, structure=neighborhood, border_value=1)
    # 
    # we obtain the final mask, containing only peaks, 
    # by removing the background from the local_min mask
#    detected_minima = local_min - eroded_background

    detected_minima= np.bitwise_xor(local_min,eroded_background)
    
    return np.where(detected_minima)


def detect_local_minima_threshold(arr,th):
    
    N= arr.ndim

    inx= detect_local_minima(-arr)
    
    inxf= np.where(arr[inx]>th)
    
    inxtot=[]
    
    for i in range(N):
        inxtot.append(inx[i][inxf])
        
#    retindx= np.array(inxtot).T

    return tuple(inxtot)
         