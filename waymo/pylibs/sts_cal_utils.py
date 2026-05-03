# -*- coding: utf-8 -*-
"""
Created on Sat Sep  9 11:17:14 2017

@author: Apu
"""

import numpy as np
import networkx as nx
import matplotlib.pyplot as plt 
from pylibs import sts_matplotlib as sts_matplotlib


def cal_run_bist(G,ref_sensor,static_errors_reordered):
    
    pdict,cal_mat= plot_cal_data(G,ref_sensor)    
    err= np.rad2deg(np.arcsin(np.abs(static_errors_reordered.flatten()-cal_mat))*2)
    err2d= err.reshape(8,32)
    
    plt.figure(4440)
    plt.matshow(err2d,vmin=0,vmax=40,cmap='jet')
    plt.figure(4441)
    plt.hist(err,bins=50)
    print('Max error in degree: ',np.amax(err2d))

    return    

    
def gen_static_cal_error(enable,ref_sensor):

    if (enable==1):    
        p=np.random.randn(8,32)+1j*np.random.randn(8,32)
        q= p/np.abs(p)
        r= q/q[0,ref_sensor]
        static_errors= r.astype('complex64')
    elif (enable==0):
        static_errors= np.ones((8,32)).astype('complex64')


    static_errors_reordered= re_order_sim_to_contig(static_errors[:,:,None])[:,:,0]
        
    return static_errors,static_errors_reordered    


def re_order_sim_to_nn(sdat):

    sdatr= np.zeros((16,16,sdat.shape[-1])).astype('complex64')

    tx_pick= np.array([0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7])
    rx_pick= np.array([0,1,0,1,0,1,0,1,0,1,0,1,0,1,0,1])

    for i in range(16):
        rxp= rx_pick[i]*8
        sdatr[i,:,:]=np.vstack((sdat[tx_pick[i],rxp:rxp+8,:],sdat[tx_pick[i],rxp+16:rxp+16+8,:]))
    
    return sdatr


def re_order_sim_to_contig(sdat):

    sdatr= np.zeros((8,32,sdat.shape[-1])).astype('complex64')
    
    txmap1= np.array([0,1,0,1,2,3,2,3])    
    txmap2= np.array([0,1,0,1,2,3,2,3])+4
    rxmap= np.tile(np.array([0,0,1,1]),2)

    for i in range(8):    
        rxoffset= rxmap[i]*16
        s1= sdat[txmap1[i],rxoffset+0:rxoffset+16,:]
        s2= sdat[txmap2[i],rxoffset+0:rxoffset+16,:]    
        sdatr[i,:,:]= np.vstack((s1,s2))
    
    return sdatr


def apply_known_gain_error():    
    cal_file=np.load('cals_02022017_matrix.npy')    
    cal_cont_format= np.zeros((8,32)).astype('complex64')
    
    for i in range(8):
        cal_cont_format[i,:]= np.append(cal_file[0+i,:],cal_file[8+i,:])
    
    cgain_fact=np.abs(cal_cont_format)
    
    return cgain_fact

def reorder_meas_to_contig(sdat_dat,ref_index):   
    sinx= np.append(np.arange(0,32,2),np.arange(1,32,2))
    tinx= np.array([0,2,1,3,4,6,5,7])
    
    pref= np.swapaxes(sdat_dat,1,0)[:,sinx,:].reshape((sdat_dat.shape[1],16,16),order='F')            
    qref= np.hstack((pref[ref_index,0:8,:],pref[ref_index,8:16,:]))
    rref= qref[tinx,:]

    return rref    

def re_order_sim_data_ui(datainp,range_index):
# (2048, 16, 16)
# time, elevation case, azimuth

    txpick1= np.array([0,1,0,1,2,3,2,3])
    txpick2= np.array([0,1,0,1,2,3,2,3])+4
    rxpick= np.tile(np.array([0,0,1,1]),4)    

    dataout= np.zeros((8,32),dtype='complex64')

    for i in range(8):
        rxp= rxpick[i]*16
        d1= datainp[txpick1[i],rxp:rxp+16,range_index]
        d2= datainp[txpick2[i],rxp:rxp+16,range_index]
        dataout[i,:]= np.append(d1,d2)
        
    return dataout


# Not for qualcomm (internal consumption)
def re_order_sim_data(datainp):
# (2048, 16, 16)
# time, elevation case, azimuth
    
    sinx= np.append(np.arange(0,32,2),np.arange(1,32,2))
    tino= np.array([0,2,1,3,4,6,5,7])
    tinx= np.append(tino,tino+8)
    sday= np.swapaxes(datainp,1,0)[:,sinx,:].reshape((datainp.shape[1],16,16),order='F')            
    dataout= sday[:,tinx,:]

    return dataout


# Not for qualcomm (internal consumption)    
def re_order_data_to_demo_format(datainp):
    
    row_pref= 0
#    row_pref= 4
    
    pick_indx1= np.array([0,1,2,3])+row_pref
    pick_indx2= np.array([8,9,10,11])+row_pref
    
    p1= datainp[:,pick_indx1,:]
    p2= datainp[:,pick_indx2,:]
    
    pc= np.dstack((p1,p2))
    dataout= np.reshape(pc,(2048,128))    
    
    return dataout


def pick_high_signal_region(dat_mag_cor,delta,vth,Asize):
#   Returns the stable signal nodes & distance groups

    datam_dB= 20*np.log10(np.abs(dat_mag_cor))
    
    rinx= np.argmax(datam_dB)
    rinx_2d= np.unravel_index(rinx,dat_mag_cor.shape)
    maxv= datam_dB[rinx_2d]
    
    if (maxv>=vth):
        inxv_2d= np.where(datam_dB>=(maxv-delta))
        inxv_1d= np.ravel_multi_index(inxv_2d,Asize)    
        dist= eval_manhatten_dist(inxv_2d,rinx,Asize)
        inx=np.argsort(dist)
        valus_group,indx_uniq= group_same_index(dist[inx],inxv_1d[inx])
    else:
        indx_uniq=np.array([])
        valus_group=[]
            
    return valus_group,indx_uniq,datam_dB


def populate_current_graph(datam_dB,data,valus_group,indx_uniq,delta,Asize):
#   Seraches for stable signal within delta around peak:
#   Extracts edges with magnitude delta not exceeding delta between neighbors

    Gsubs= nx.DiGraph()

    counter=1
    cur_rad=indx_uniq[counter]
    conn_status=[]
    conn_status.append(1)
    
    while (cur_rad == counter):
        break_counter=0
        listx= valus_group[counter]
        listy= valus_group[counter-1]
        conn_status_lookahead=[]
        for i in range(len(listx)):
            p= listx[i]
            for j in range(len(listy)):
                q= listy[j] 
                #print(counter,p,q)
                maxi = max(p,q)
                mini = min(p,q)
                maxi_2d= np.unravel_index(maxi,Asize)
                mini_2d= np.unravel_index(mini,Asize)                                    
                mag1= datam_dB[maxi_2d]
                mag2= datam_dB[mini_2d]
                mage= np.abs(mag1-mag2)
                dist= eval_manhatten_dist_2d(p,q,Asize)            
                if ((mage<=delta)&((dist==1)&(conn_status[j]))):
                    #print(counter, break_counter, p,q)
                    break_counter +=1
                    d1= data[maxi_2d]
                    d2= data[mini_2d]
                    #print(d1,d2)                
                    Gsubs.add_node(maxi,mag=np.abs(d1),max=np.abs(d1),noc=1,pli=maxi_2d)
                    Gsubs.add_node(mini,mag=np.abs(d2),max=np.abs(d2),noc=1,pli=mini_2d)
                    dp= np.angle(d1)-np.angle(d2)
                    du= np.exp(1j*dp)
                    Gsubs.add_edge(maxi,mini,mag=dp,noc=1,ucv=du)
            if (break_counter==0):
                conn_status_lookahead.append(0)
            else:
                conn_status_lookahead.append(1)
        conn_status= conn_status_lookahead.copy()
        #print(conn_status)
        if (break_counter==0): 
            print('gap found')
            break
        counter += 1
        if (counter<=indx_uniq.size-1):
            cur_rad = indx_uniq[counter]
        else:
            break

    return Gsubs


def populate_current_graph_retired(datam_dB,data,valus_group,indx_uniq,delta,Asize):
#   Seraches for stable signal within delta around peak:
#   Extracts edges with magnitude delta not exceeding delta between neighbors

    Gsubs= nx.DiGraph()

    counter=1
    cur_rad=indx_uniq[counter]
    conn_status=[]
    conn_status.append(1)
    
    while (cur_rad == counter):
        break_counter=0
        listx= valus_group[counter]
        listy= valus_group[counter-1]
        conn_status_lookahead=[]
        for i in range(len(listx)):
            p= listx[i]
            for j in range(len(listy)):
                q= listy[j] 
                #print(counter,p,q)
                maxi = max(p,q)
                mini = min(p,q)
                maxi_2d= np.unravel_index(maxi,Asize)
                mini_2d= np.unravel_index(mini,Asize)                                    
                mag1= datam_dB[maxi_2d]
                mag2= datam_dB[mini_2d]
                mage= np.abs(mag1-mag2)
                dist= eval_manhatten_dist_2d(p,q,Asize)            
                if ((mage<=delta)&((dist==1)&(conn_status[j]))):
                    #print(counter, break_counter, p,q)
                    break_counter +=1
                    d1= data[maxi_2d]
                    d2= data[mini_2d]
                    #print(d1,d2)                
                    Gsubs.add_node(maxi,{'mag': np.abs(d1),'max': np.abs(d1), 'noc': 1,'pli': maxi_2d})
                    Gsubs.add_node(mini,{'mag': np.abs(d2),'max': np.abs(d2), 'noc': 1,'pli': mini_2d})
                    dp= np.angle(d1)-np.angle(d2)
                    du= np.exp(1j*dp)
                    Gsubs.add_edge(maxi,mini,{'mag': dp,'noc': 1,'ucv': du})
            if (break_counter==0):
                conn_status_lookahead.append(0)
            else:
                conn_status_lookahead.append(1)
        conn_status= conn_status_lookahead.copy()
        #print(conn_status)
        if (break_counter==0): 
            print('gap found')
            break
        counter += 1
        if (counter<=indx_uniq.size-1):
            cur_rad = indx_uniq[counter]
        else:
            break

    return Gsubs
    

def plot_sts_graph(G,Asize,fig_no):
#   Plot a rectangular graph/tree

#    fig= plt.figure(fig_no,figsize=(12,12))

    maxv= max(Asize[0],Asize[1])
    minv= min(Asize[0],Asize[1])

    inx= np.arange(0,Asize[0]*Asize[1])
    inx_2d= np.unravel_index(inx,Asize)    
    plt.plot(inx_2d[1],inx_2d[0],'bo',ms=10)

    for p in G.edges():
        inx_2d_a= np.unravel_index(p[0],Asize) 
        inx_2d_b= np.unravel_index(p[1],Asize)
        #print(p,inx_2d_a,inx_2d_b)
        xcord= np.array([inx_2d_a[1],inx_2d_b[1]])
        ycord= np.array([inx_2d_a[0],inx_2d_b[0]])
        t=plt.text(np.mean(xcord),np.mean(ycord),str(G.edges[p[0],p[1]]['noc']))
        plt.plot(xcord,ycord,'-m',lw=3,alpha=0.6)
    
    plt.grid('on')    
    plt.axis('equal')
    plt.axis([-2,maxv+1,-2,minv+1])
    plt.gca().set_aspect('equal', adjustable='box')
#    plt.gcf().texts.remove(t)

    return

    
def merge_graphs(Gm,Gs):
#   Merge 2 graphs

#   Compute node intersections
    Ni= set(Gm.nodes())&set(Gs.nodes())    

#   Compute edge intersections
    Ei= set(Gm.edges())&set(Gs.edges())

#   Merge main & sub graphs - non-intersecting nodes and edges are handled by networkX:

# Custom updates by steradian

    Gc= (nx.compose(Gm,Gs)).copy()

#   updating nodes if intersection non-empty:

    if (Ni!=set()):    
        for i in Ni:
            TotalCount= Gm.node[i]['noc']+Gs.node[i]['noc']
            wm= Gm.node[i]['noc']/TotalCount
            ws= Gs.node[i]['noc']/TotalCount
            Newmag= wm*Gm.node[i]['mag']+ws*Gs.node[i]['mag']
            Gc.node[i]['mag']= Newmag

            if (Gm.node[i]['max']>=Gs.node[i]['max']):
                Gc.node[i]['mag']=Gm.node[i]['max']
            else:
                Gc.node[i]['mag']=Gs.node[i]['max']
                            
            Gc.node[i]['noc']= TotalCount
            #print(i,wm,ws,Newmag,TotalCount)

#   updating edges if intersection non-empty:

    if (Ei!=set()):    
        for i in Ei:
            a= i[0]
            b= i[1]
            TotalCount= Gm.edges[a,b]['noc']+Gs.edges[a,b]['noc']
            wm= Gm.edges[a,b]['noc']/TotalCount
            ws= Gs.edges[a,b]['noc']/TotalCount
            Gc.edges[a,b]['ucv']= wm*Gm.edges[a,b]['ucv']+ws*Gs.edges[a,b]['ucv']
            Gc.edges[a,b]['noc']= TotalCount
            Gc.edges[a,b]['mag']= np.angle(Gc.edges[a,b]['ucv'])
            
    return Ni,Ei,Gc.copy()


def set_main_graph(Nrow,Ncol):
    import os
    
    grafname= './mygraph.p'
    maxfname= './mygraph_max.npy'
    
    if (os.path.isfile(grafname)):
        print('WARNING: re-using previously saved graph!!')
        Gmain= nx.read_gpickle(grafname)
        brx_dat_fft_hist= np.load(maxfname)
    else:
        Gmain= nx.DiGraph()    
        Nnode= Nrow*Ncol        
        for i in range(Nnode):
            inx_2d= np.unravel_index(i,(Nrow,Ncol))
            Gmain.add_node(i,mag= 0,max=0,noc=1,pli=inx_2d)

        brx_dat_fft_hist= np.zeros((Nrow,Ncol))
        
    return Gmain,brx_dat_fft_hist


def group_same_index(indx,valus):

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
            valus_group.append(valus[start_inx:boundary_index[i]+1])
            start_inx= boundary_index[i]+1
                
    return valus_group,indx_uniq


def eval_manhatten_dist_2d(inxa,inxb,asize):
    inxa_2d= np.unravel_index(inxa,asize)
    inxb_2d= np.unravel_index(inxb,asize)    
    dist= np.abs(inxa_2d[0]-inxb_2d[0])+np.abs(inxa_2d[1]-inxb_2d[1])                
    return dist


def eval_manhatten_dist(inxv_2d,rinx,asize):
    rinx_2d= np.unravel_index(rinx,asize)
    dist= np.abs(inxv_2d[0]-rinx_2d[0])+np.abs(inxv_2d[1]-rinx_2d[1])                
    return dist


def gen_fake_sensor_data(Nrow,Ncol):
    x= np.arange(0,Ncol,1)
    y= np.arange(0,Nrow,1)
    Xo = np.random.randint(0,Ncol)
    Yo = np.random.randint(0,Nrow)
    
    X,Y= np.meshgrid(x,y)
    dataR= np.exp(-10.0*((X-Xo)/32)**2-10.0*((Y-Yo)/8)**2)+np.random.randn(Nrow,Ncol)*0.1
    dataI= np.exp(-10.0*((X-Xo)/30)**2-10.0*((Y-Yo)/5)**2)+np.random.randn(Nrow,Ncol)*0.1
    data1= dataR+1j*dataI

    Xo = np.random.randint(0,Ncol)
    Yo = np.random.randint(0,Nrow)
    
    X,Y= np.meshgrid(x,y)
    dataR= np.exp(-10.0*((X-Xo)/32)**2-10.0*((Y-Yo)/8)**2)+np.random.randn(Nrow,Ncol)*0.1
    dataI= np.exp(-10.0*((X-Xo)/30)**2-10.0*((Y-Yo)/5)**2)+np.random.randn(Nrow,Ncol)*0.1
    data2= dataR+1j*dataI

    data= data1+data2
    
    return data


def refer_to_one_reference_sensor(Gmain,irefsen):
    
    p=nx.shortest_path(Gmain.to_undirected(),source=irefsen)
    
    cal_dict={}

    cal_mat= np.zeros(256)*1j
    
    for keyx in p.keys():
        pval= p[keyx]
        Nval= len(pval)
    
        perr= 1+1j*0
        
        if (Nval>1):
            for i in range(Nval-1):
                if (pval[i]<pval[i+1]):
                    pdir= Gmain[pval[i+1]][pval[i]]['ucv']
                    perr= perr*pdir
                else:
                    pdir= Gmain[pval[i]][pval[i+1]]['ucv']
                    perr= perr*np.conj(pdir)    
            cal_dict[keyx]= perr
            cal_mat[keyx]= perr

    cal_dict[irefsen]= 1+1j*0
    cal_mat[irefsen]= 1+1j*0

    return cal_dict,cal_mat


def plot_cal_data(Gmain,iref):
    
    hcol,scol= sts_matplotlib.set_good_colors_markers()
    
    pdict,cal_mat= refer_to_one_reference_sensor(Gmain,iref)
        
    fig_no=999
    
    plt.figure(fig_no)       
    
    for pkey in pdict.keys():
        z= pdict[pkey]    
        if ((pkey>=32)&(pkey<=63)):    
            plt.plot(z.real,z.imag,'rs',ms=14)
        elif ((pkey>=0)&(pkey<=31)):
            plt.plot(z.real,z.imag,'ko',ms=14)
        elif ((pkey>=64)&(pkey<=95)):    
            plt.plot(z.real,z.imag,'gd',ms=14)
        elif ((pkey>=96)&(pkey<=127)):    
            plt.plot(z.real,z.imag,'yo',ms=14)
        elif ((pkey>=128)&(pkey<=159)):    
            plt.plot(z.real,z.imag,'c.',ms=14)
    
    zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
    plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
    plt.axis('equal')
    plt.axis([-1.5,1.5,-1.5,1.5]);
    plt.gca().set_aspect('equal', adjustable='box');
    plt.grid('on')

    return pdict,cal_mat

def Graph_to_Matrix(G,Nrow,Ncol):

    Graph_Mat= np.zeros((2*Nrow-1,2*Ncol-1)).astype('int')
    
    for p in G.edges():
        P1= G.node[p[0]]['pli']
        P2= G.node[p[1]]['pli']        
        Pavg= (np.array(P1)+np.array(P2))/2
        Px= np.round(Pavg/0.5).astype('int')
        Graph_Mat[Px[0],Px[1]]= G.edges[p[0],p[1]]['noc']        
            
    return Graph_Mat

def analyze_cal(fname,Nrow,Ncol):
    import sts_cal_utils    
    colx,symx= sts_matplotlib.set_good_colors_markers()
    
    G=nx.read_gpickle(fname)
    
    # Graph with occurance
    
#    sts_cal_utils.plot_sts_graph(G,[Nrow,Ncol],111)
    
    # Plot all RX delta against TX
    
    plt.figure(1)
    plt.title('RX delta against TX')
    for i in range(Ncol-1):
        plt.subplot(2,Ncol//2,i+1)
        plt.title('RX'+str(i+1)+'-RX'+str(i))
        for j in range(Nrow):
            z= G.edges[i+1+j*Ncol,i+j*Ncol]['ucv']    
            plt.plot(z.real,z.imag,c=colx[j],marker=symx[j],ms=10)
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
        plt.axis('equal')
        plt.axis([-1.5,1.5,-1.5,1.5]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid('on')
    
    # left edge
    # Plot all left TX delta against RX
        
    plt.figure(2)
    plt.title('TX delta against RX')
    for i in range(Nrow-1):
        plt.subplot(2,Nrow,i+1)
        plt.title('TX'+str(i+1)+'-TX'+str(i))
        for j in range(Ncol//2):
            inx1= j+(i+1)*Ncol
            inx2= j+i*Ncol
            print(inx1,inx2)
            z= G.edges[j+(i+1)*Ncol,j+i*Ncol]['ucv']    
            plt.plot(z.real,z.imag,c=colx[j],marker=symx[j],ms=12)
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
        plt.axis('equal')
        plt.axis([-1.5,1.5,-1.5,1.5]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid('on')
    
    # right edge
    # Plot all right TX delta against RX
    
    plt.figure(3)
    plt.title('TX delta against RX')
    for i in range(Nrow-1):
        plt.subplot(2,Nrow,i+1)
        plt.title('TX'+str(i+1)+'-TX'+str(i))
        for j in range(Ncol//2):
            inx1= Ncol//2+j+(i+1)*Ncol
            inx2= Ncol//2+j+i*Ncol
            print(inx1,inx2)
            z= G.edges[Ncol//2+j+(i+1)*Ncol,Ncol//2+j+i*Ncol]['ucv']    
            plt.plot(z.real,z.imag,c=colx[j],marker=symx[j],ms=12)
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
        plt.axis('equal')
        plt.axis([-1.5,1.5,-1.5,1.5]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid('on')
    
    
    # left to right RX consistency
    # Plot all right TX delta against RX
    
    plt.figure(4)
    plt.title('TX delta against RX')
    Nmax= (Ncol//2-1)
    for k in range(Nrow):
        for i in range(Ncol//2-1):
            plt.subplot(Nrow,Ncol//2-1,(i+1)+k*Nmax)
            plt.title('RX'+str(i+1)+'-TX'+str(i))
            for j in range(2):
                inx1= k*Ncol+j*Ncol//2+(i+1)
                inx2= k*Ncol+j*Ncol//2+i
                print(inx1,inx2)
                z= G.edges[inx1,inx2]['ucv']    
                plt.plot(z.real,z.imag,c=colx[j],marker=symx[j],ms=12)
            zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
            plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
            plt.axis('equal')
            plt.axis([-1.5,1.5,-1.5,1.5]);
            plt.gca().set_aspect('equal', adjustable='box');
            plt.grid('on')

    return    

