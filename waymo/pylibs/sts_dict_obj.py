# -*- coding: utf-8 -*-
"""
Created on Wed Mar 15 14:55:54 2017

@author: Apu
"""

import numpy as np
from copy import deepcopy
from multiprocessing.dummy import Pool as ThreadPool 
from pylibs import sts_antenna as sts_antenna
from pylibs import sts_set_params as sts_set_params
from pylibs import sts_rcs_caller as sts_rcs_caller
#from pylibs import sts_motion as sts_motion
from pylibs import sts_matplotlib as sts_matplotlib
from pylibs import sts_cad_modeling as sts_cad_modeling
import os
from pylibs import sts_vector as sts_vector

class sts_webui_obj:

    sts_vars, obj_dict, scene_dict= None, None, None
    
    def __init__(self,cmode):

        if(sts_webui_obj.sts_vars is None):
            sts_webui_obj.sts_vars= {}
            
            fname1 = '..//control_files//control_file_root.txt'
            sts_set_params.read_control_file(fname1,sts_webui_obj.sts_vars)
        
        self.sts_vars= deepcopy(sts_webui_obj.sts_vars)

        self.seperator_string=  '\nEND\n'

        if (cmode!='lite'):
            if(sts_webui_obj.obj_dict is None):    
                scene_file_name= '..//control_files//scene_file_root.txt'
                sts_webui_obj.obj_dict= sts_set_params.read_model_files(scene_file_name)                        
            self.obj_dict= deepcopy(sts_webui_obj.obj_dict)    

            if(sts_webui_obj.scene_dict is None):    
                scene_file_name= '..//control_files//scene_file_root.txt'            
                sts_webui_obj.scene_dict= sts_set_params.read_scene_files(scene_file_name,self.obj_dict)                        
            self.scene_dict= deepcopy(sts_webui_obj.scene_dict)

#        R,N,DX,Nx,DY,Ny,alpha= 10,72,170,501,170,501,1.5
#        sts_motion.generate_motion_dictionary(R,N,DX,Nx,DY,Ny,alpha)
        
        self.motion_dict= np.load("..//control_files//sts_motion_db.npz")


    def create_offline_data_folders(self):
        optionsx= ['AUTOMOTIVE','DRONE','SURVEILLANCE','CUSTOM']
        
        d0= './offline_files/Antenna/'
        d1= './offline_files/RCS_chart/'
        d2= './offline_files/RCS_image/'
        d3= './offline_files/Range_FFT/'
        d4= './offline_files/Recon/'
        d5= './offline_files/Movies/'
        
        if not os.path.exists(d0): 
            os.makedirs(d0)

        if not os.path.exists(d1): 
            os.makedirs(d1)
        
        for p in optionsx:
            if not os.path.exists(d2+p): os.makedirs(d2+p)
            if not os.path.exists(d3+p): os.makedirs(d3+p)
            if not os.path.exists(d4+p): os.makedirs(d4+p)                
            if not os.path.exists(d5+p): os.makedirs(d5+p)                

        return


    def build_movies_stills(self):        

        optionsx= ['AUTOMOTIVE','DRONE','SURVEILLANCE']
        fpath1= './offline_files/Movies/CUSTOM/'
        fpath2= './offline_files/Movies/'

        Nframes=400        
        resy= 720*2

        sts_cad_modeling.convert_object_to_images(fpath1,self.obj_dict,resy,self.sts_vars['En_Plots'])
                        
        for keyx in optionsx:
            sts_cad_modeling.convert_scene_to_images(fpath2,keyx,Nframes,self.motion_dict,self.scene_dict,resy,self.sts_vars['En_Plots'])


        return        

    def recompute_derived_parameters(self,DictIn):

        sts_set_params.compute_derived_parameters(self.sts_vars)
        
        return


    def obj_dump_antenna_gen_file_name(self):
        
        base_name= './offline_files/Antenna/'
        tag_name='dump_antenna_'
                           
        if (self.sts_vars['UI_FREQUENCY']==79e9):
            key1= 'H'
        elif (self.sts_vars['UI_FREQUENCY']==24e9):
            key1= 'L'
        else:
            key1= 'H'
        
        if (self.sts_vars['UI_FOV']=='high'): 
            key2= 'H'
        elif (self.sts_vars['UI_FOV']=='low'):
            key2= 'L'
            
        if (self.sts_vars['UI_ANTENNA_RESOLUTION']=='high'):
            key3= 'H'
        elif (self.sts_vars['UI_ANTENNA_RESOLUTION']=='low'):
            key3= 'L'
        else:
            key3= 'C'
        
        case_extension= '_'+key1+key2+key3
        
        fname= base_name+tag_name+case_extension+'.npz'

        return fname

                        
    def obj_dump_antenna(self):

        fname= self.obj_dump_antenna_gen_file_name()

        if (os.path.isfile(fname) & (self.sts_vars['Reuse_Compute']=='Y')):
            print('Warning!!: Re-using existing file')
            sant= np.load(fname)
        else:
            lamo= self.sts_vars['lamo']
    
            Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= sts_antenna.set_antenna_geometry(self.sts_vars)                
            Ant_TX_Shapes,Ant_RX_Shapes= sts_antenna.create_antenna_shapes(NRXSA,NTXSA,LRXMA,LTXMA,DRXSA,DTXSA,PaTX,PaRX,lamo)        
            Patt_Matrix,TXSA_Matrix,RXSA_Matrix= sts_antenna.compute_antenna_pattern(Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,self.sts_vars)
            
            sant= {}
            sant['Ant_RX_Shapes']= Ant_RX_Shapes
            sant['Ant_TX_Shapes']= Ant_TX_Shapes
            sant['Ant_RX_Center']= LRXMA[:,0:2]*lamo
            sant['Ant_TX_Center']= LTXMA[:,0:2]*lamo
            all_pat= np.hstack((TXSA_Matrix[:,0:3],RXSA_Matrix[:,1:3],Patt_Matrix[:,1:3]))
            sant['TXSA_RXSA_Allpat']= all_pat
            np.savez(fname,**sant)            
        if (self.sts_vars['En_Plots']=='Y'):
            
            #sant['Ant_TX_Shapes'],sant['Ant_RX_Shapes']            
            sts_matplotlib.plot_antenna_direct(sant,1712)
            sts_matplotlib.plot_pattern_rect(self.sts_vars['Nphi'],sant,1713)
            sts_matplotlib.plot_pattern_polar(sant,1714)

        return sant            


    def obj_dump_antenna_build(self):
        
        fre= [79e9,24e9]
        res= ['high','low']
        fov= ['low','high']
        
        temp={}
                
        #   antenna data:
        
        print('Begin building antenna offline data')
                          
        for pfre in fre:
            self.sts_vars['UI_FREQUENCY']= pfre
            self.sts_vars['fo']= pfre
            self.recompute_derived_parameters(temp)
            for pfov in fov:
                self.sts_vars['UI_FOV']= pfov                
                for pres in res:
                    self.sts_vars['UI_ANTENNA_RESOLUTION']= pres
                    print(pfre,pfov,pres)
                    sant= self.obj_dump_antenna()        
                
        print('Done building antenna offline data')
        
        return


    def obj_dump_antenna_2d(self):

        Nx= 142
        Ny= 142

        clevels= np.arange(0,45,5)
                
        Ldir,X,Y= sts_vector.gen_points_sph(0.01,0.01,Nx,Ny)

        Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= sts_antenna.set_antenna_geometry(self.sts_vars)                
        
        Patt_Matrix= sts_antenna.compute_antenna_pattern_2d(Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,Ldir,hsub,self.sts_vars)

        if (self.sts_vars['En_Plots']=='Y'):
            sts_matplotlib.create_contour(X,Y,Patt_Matrix.reshape(Nx,Ny),clevels,9898)
                                    
        return Patt_Matrix,X,Y


    def em_gen_em_preamble(self):

# extract the scene key:

        keyx= self.sts_vars['UI_SCENE']

# Get the antenna 
        
        Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= sts_antenna.set_antenna_geometry(self.sts_vars)                

        Ant_Frame= sts_antenna.create_antenna_frame(LTXMA,LRXMA)

# Get the antenna location & orientation of selected frame:

        if (keyx!='CUSTOM'):
            iframe= self.sts_vars['UI_FRAME_NO']
            motion_dat= self.motion_dict[keyx][iframe,:,:]
            Ms=  motion_dat[:,np.array([3,2,1])]
            Mx= np.linalg.inv(Ms)
        else:
            Ms=  np.eye(3)
            Mx= Ms
            
# Convert antenna to global co-ordinates

        lamo= self.sts_vars['lamo']
    
        Ant_Dict={}
            
        Ant_Dict['LTXMA']=  np.dot(LTXMA*lamo,Mx)
        Ant_Dict['LRXMA']=  np.dot(LRXMA*lamo,Mx)
        Ant_Dict['CTXSA']=  np.dot(CTXSA*lamo,Mx)
        Ant_Dict['CRXSA']=  np.dot(CRXSA*lamo,Mx)
        Ant_Dict['PaTX']= PaTX
        Ant_Dict['PaRX']= PaRX
        Ant_Dict['hsub']= hsub

        Ant_Dict['Ant_Frame']= np.dot(Ant_Frame*lamo,Mx) 

        Ant_Dict['Ant_Orie']= Ms

        if (keyx!='CUSTOM'):
            Ant_Dict['Ant_Orig']= motion_dat[:,0]
        else:
            Ant_Dict['Ant_Orig']= np.array([0,0.8,-50])
            
        self.Ant_Dict= Ant_Dict
        
        return 


    def cal_gen_em_preamble(self):

# extract the scene key:

        keyx= self.sts_vars['UI_SCENE']

# Get the antenna 
        
        Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= sts_antenna.set_sensor_and_sequence_stsrdr4p1(self.sts_vars)

        Ant_Frame= sts_antenna.create_antenna_frame(LTXMA,LRXMA)

# Get the antenna location & orientation of selected frame:

        if (keyx!='CUSTOM'):
            iframe= self.sts_vars['UI_FRAME_NO']
            motion_dat= self.motion_dict[keyx][iframe,:,:]
            Ms=  motion_dat[:,np.array([3,2,1])]
            Mx= np.linalg.inv(Ms)
        else:
            Ms=  np.eye(3)
            Mx= Ms
            
# Convert antenna to global co-ordinates

        lamo= self.sts_vars['lamo']
    
        Ant_Dict={}
            
        Ant_Dict['LTXMA']=  np.dot(LTXMA*lamo,Mx)
        Ant_Dict['LRXMA']=  np.dot(LRXMA*lamo,Mx)
        Ant_Dict['CTXSA']=  np.dot(CTXSA*lamo,Mx)
        Ant_Dict['CRXSA']=  np.dot(CRXSA*lamo,Mx)
        Ant_Dict['PaTX']= PaTX
        Ant_Dict['PaRX']= PaRX
        Ant_Dict['hsub']= hsub

        Ant_Dict['Ant_Frame']= np.dot(Ant_Frame*lamo,Mx) 

        Ant_Dict['Ant_Orie']= Ms

        if (keyx!='CUSTOM'):
            Ant_Dict['Ant_Orig']= motion_dat[:,0]
        else:
            Ant_Dict['Ant_Orig']= np.array([0,0.8,-50])
            
        self.Ant_Dict= Ant_Dict
        
        return 


    def obj_obj_gen_rcs_chart_file_name(self):

        base_name= './offline_files/RCS_chart/'
        tag_name= 'sts_rcs_chart_'

        if (self.sts_vars['UI_SCENE']=='CUSTOM'):
            key1= self.sts_vars['UI_CUSTOM_SELECTION']
        else:
            key1= 'Sphere'            

        if   (self.sts_vars['UI_FREQUENCY']== 24e9):        
            key2= '_L'
        elif (self.sts_vars['UI_FREQUENCY']== 79e9):
            key2= '_H'

        fname= base_name+tag_name+key1+key2+'.npz'
            
        return fname
        

    def obj_gen_rcs_chart(self):

        fname= self.obj_obj_gen_rcs_chart_file_name()

        if (os.path.isfile(fname) & (self.sts_vars['Reuse_Compute']=='Y')):
            print('Warning!!: Re-using existing file')            
            s_rcs_chart= np.load(fname)
        else:
            temp={}
            key= self.sts_vars['UI_CUSTOM_SELECTION']                        
            self.sts_vars['fo']= self.sts_vars['UI_FREQUENCY']
            self.recompute_derived_parameters(temp)                       
            P= self.obj_dict[key][0]    
            F= self.obj_dict[key][1]
            RS= np.repeat(self.obj_dict[key][2],F.shape[0])
            data_matrix_rcs,data_matrix_obj= sts_rcs_caller.gen_rcs_chart_data(self.sts_vars,P,F,RS)
                            
            s_rcs_chart={}
            s_rcs_chart['data_matrix_rcs']= data_matrix_rcs
            s_rcs_chart['data_matrix_obj']= data_matrix_obj
            np.savez(fname, **s_rcs_chart)
                    
        if (self.sts_vars['En_Plots']=='Y'):
            sts_matplotlib.show_rcs_plot(s_rcs_chart['data_matrix_rcs'],s_rcs_chart['data_matrix_obj'],2110)

        return s_rcs_chart


    def obj_gen_rcs_chart_build(self):

        freq_list= [24e9,79e9]        
        custom_rcs_list= ['Car','Jeep','Cycle','Human','Denis','Mei','Tree','Plant','Sphere','Cylinder','Dome_Light_Tall','Dome_Light_Short']

        print('Begin building rcs chart offline data')

        for freq in freq_list:
            self.sts_vars['UI_FREQUENCY']= freq
            for key in custom_rcs_list:
                self.sts_vars['UI_CUSTOM_SELECTION']=key                                        
                print(freq,key)            
                s_rcs_chart= self.obj_gen_rcs_chart()

        print('Done building rcs chart offline data')

        return


    def obj_gen_rcs_image_build_custom(self):
        """
        Generates RCS Image
        """

        self.sts_vars['UI_SCENE']= 'CUSTOM'

        freq_list= [24e9,79e9]        

        custom_rcs_list= ['Car','Jeep','Cycle','Human','Denis','Mei','Tree','Plant','Sphere','Cylinder','Dome_Light_Tall','Dome_Light_Short']

        temp={}

        print('Begin building rcs image  custom offline data')

        for freq in freq_list:
            self.sts_vars['UI_FREQUENCY']= freq
            self.sts_vars['fo']= freq
            self.recompute_derived_parameters(temp)                 
            for key in custom_rcs_list:
                self.sts_vars['UI_CUSTOM_SELECTION']= key              
                print(freq,key)            
                self.obj_gen_rcs_image()

        print('Done building rcs image  custom offline data')
                
        return


    def obj_gen_rcs_image_build_dynamic(self):
        """
        Generates RCS Image
        """

        Nframes= 400

        freq_list= [24e9,79e9]        
        custom_rcs_list= ['SURVEILLANCE', 'DRONE', 'AUTOMOTIVE']
        
        temp={}

        print('Begin building rcs image dynamic offline data')

        for freq in freq_list:
            self.sts_vars['UI_FREQUENCY']= freq
            self.sts_vars['fo']= freq
            self.recompute_derived_parameters(temp)                 
            for key in custom_rcs_list:
                self.sts_vars['UI_SCENE']= key                
                for iframe in range(Nframes):
                    print(freq,key,iframe)
                    self.sts_vars['UI_FRAME_NO']= iframe
                    self.obj_gen_rcs_image()

        print('Done building rcs image dynamic offline data')

        return


    def obj_gen_rcs_image_file_name(self):

        keyx= self.sts_vars['UI_SCENE']

        base_name= './offline_files/RCS_image/'+keyx+'/'
        tag_name= 'sts_rcs_image_'
        
        if (keyx!='CUSTOM'):
            fname= base_name+tag_name
            iframe=self.sts_vars['UI_FRAME_NO']                    
            if   (self.sts_vars['UI_FREQUENCY']== 24e9):        
                dname= fname+keyx+'_'+str(iframe)+'_L.npz'
            elif (self.sts_vars['UI_FREQUENCY']== 79e9):
                dname= fname+keyx+'_'+str(iframe)+'_H.npz'                    
        else:
            oname= self.sts_vars['UI_CUSTOM_SELECTION']
            fname= base_name+tag_name
            if   (self.sts_vars['UI_FREQUENCY']== 24e9):        
                dname= fname+oname+'_L.npz'
            elif (self.sts_vars['UI_FREQUENCY']== 79e9):
                dname= fname+oname+'_H.npz'        

        return dname
        

    def obj_gen_rcs_image(self):
        """
        Generates RCS Image
        """

        fname= self.obj_gen_rcs_image_file_name()

        if (os.path.isfile(fname) & (self.sts_vars['Reuse_Compute']=='Y')):
            print('Warning!!: Re-using existing file')            
            s_rcs_image= np.load(fname)
        else:

            keyx= self.sts_vars['UI_SCENE']            
            if (keyx!='CUSTOM'):
                scene_dat= self.scene_dict['SCENE_'+keyx]
                P=  scene_dat[0]
                F=  scene_dat[1]
                RS= scene_dat[2]
                self.em_gen_em_preamble()
            else:
                keyy= self.sts_vars['UI_CUSTOM_SELECTION']
                scene_dat= self.obj_dict[keyy]
                P=  scene_dat[0]
                F=  scene_dat[1]
                RS= scene_dat[2]*np.ones(F.shape[0])                        
                self.em_gen_em_preamble()
                self.Ant_Dict['Ant_Orig']= np.array([0,0.8,-20])
            
            orig_radar_pc,CFPC,ORPC,visfun,TF,V,Nodes,ant_pc= sts_rcs_caller.gen_em_data_rcs_vis(self.sts_vars,P,F,RS,self.Ant_Dict)
            s_rcs_image={}
            s_rcs_image['orig_radar_pc']= orig_radar_pc 
            s_rcs_image['CFPC']= CFPC 
            s_rcs_image['ORPC']= ORPC 
            s_rcs_image['visfun']= visfun 
            s_rcs_image['TF']= TF 
            s_rcs_image['V']= V
            s_rcs_image['Nodes']= Nodes
            s_rcs_image['ant_pc']= ant_pc

            np.savez(fname, **s_rcs_image)
            
        if (self.sts_vars['En_Plots']=='Y'):
            sts_matplotlib.plot_rcs_image(s_rcs_image,self.sts_vars['UI_SCENE'])
            import sts_cad_visualization as sts_cad_visualization
            sts_cad_visualization.show_pointcloud(s_rcs_image['ORPC'],np.vstack((s_rcs_image['CFPC'],s_rcs_image['ant_pc'])),self.sts_vars)
                
        return s_rcs_image


    def obj_range_fft_gen_file_name(self):
        
        base_name= './offline_files/Range_FFT/'
        tag_name='range_fft_'
        
        iframe= self.sts_vars['UI_FRAME_NO']
        
        key= self.sts_vars['UI_SCENE']
        cobj= self.sts_vars['UI_CUSTOM_SELECTION']
           
        if (self.sts_vars['UI_FREQUENCY']==79e9):
            key1= 'H'
        elif (self.sts_vars['UI_FREQUENCY']==24e9):
            key1= 'L'
        
        if (self.sts_vars['UI_FOV']=='high'): 
            key2= 'H'
        elif (self.sts_vars['UI_FOV']=='low'):
            key2= 'L'
            
        if (self.sts_vars['UI_ANTENNA_RESOLUTION']=='high'):
            key3= 'H'
        elif (self.sts_vars['UI_ANTENNA_RESOLUTION']=='low'):
            key3= 'L'
        else:
            key3= 'C'

        
        case_extension= '_'+key1+key2+key3
        
        if (key!='CUSTOM'):
            fname= base_name+key+'/'+tag_name+key+case_extension+'_'+str(iframe)+'.npz'
        else:
            fname= base_name+key+'/'+tag_name+cobj+case_extension+'.npz'

        return fname


    def obj_gen_range_fft(self):
        """
        Generates EM data across all sensors / frame
        """

        temp= {}

        fname= self.obj_range_fft_gen_file_name()
        
        if (os.path.isfile(fname) & (self.sts_vars['Reuse_Compute']=='Y')):
            print('Warning!!: Re-using existing file')
            s_range_fft= np.load(fname)
        else:    
            Ncurves=4    
            keyx= self.sts_vars['UI_SCENE']    
            self.em_gen_em_preamble()
            ADC_dBFS_to_dBm_shift= self.sts_vars['ADC_dBFS_to_dBm_shift']
            
            if (keyx!='CUSTOM'):
                scene_dat= self.scene_dict['SCENE_'+keyx]
                P=  scene_dat[0]
                F=  scene_dat[1]
                RS= scene_dat[2]
            else:
                keyy= self.sts_vars['UI_CUSTOM_SELECTION']
                scene_dat= self.obj_dict[keyy]
                P=  scene_dat[0]
                F=  scene_dat[1]
                RS= scene_dat[2]*np.ones(F.shape[0])            
                self.Ant_Dict['Ant_Orig']= np.array([0,1.0,-150])

            self.sts_vars['fo']= self.sts_vars['UI_FREQUENCY']
            self.recompute_derived_parameters(temp)
                        
            brx_dat= sts_rcs_caller.gen_em_data(self.sts_vars,P,F,RS,self.Ant_Dict)
    
            Ntx= brx_dat.shape[0]
            Nrx= brx_dat.shape[1]
            Npo= self.sts_vars['maxi']
            inx= np.random.randint(0,Ntx*Nrx,Ncurves)
                    
            distx,brxs,brxs_sensor_dBm,brxs_beamfo_dBm= sts_rcs_caller.compute_range_fft(self.sts_vars,brx_dat)
    
            s1= brxs_sensor_dBm.reshape(-1,Npo).T
            s2= brxs_beamfo_dBm[0,:,:].T
            
            s_range_fft={}
            s_range_fft['distx']= distx
            s_range_fft['brx_dat']= brx_dat
            s_range_fft['brxs']= brxs
            s_range_fft['brxs_sensor_dBm']= s1[:,inx]-ADC_dBFS_to_dBm_shift
            s_range_fft['brxs_beamfo_dBm']= s2-ADC_dBFS_to_dBm_shift           
            np.savez(fname, **s_range_fft)

        if (self.sts_vars['En_Plots']=='Y'):
            sts_matplotlib.plot_range_fft(s_range_fft)            
                                
        return s_range_fft


    def obj_angular_accuracy_check(self,data_folder):
        """
        Generates EM data across all sensors / frame
        """

        temp= {}
        
        self.sts_vars['UI_SCENE']='CUSTOM'
        
        scale_fact= 0.1
        self.em_gen_em_preamble()
        keyy= self.sts_vars['UI_CUSTOM_SELECTION']
        scene_dat= self.obj_dict[keyy]
        P=  scene_dat[0]*scale_fact
        Ps= P+np.array([0,0,20])
        uR= np.array([0,1,0]) # 0,1,0 for azimuth 1,0,0 for elevation
        self.Ant_Dict['Ant_Orig']= np.array([0,scale_fact,0])
        self.sts_vars['fo']= self.sts_vars['UI_FREQUENCY']
        self.recompute_derived_parameters(temp)
            
        Nframes= 360
        
        for i in range(Nframes):
            ang= i/4         
            P1= sts_vector.rotate_around_vector(uR,+ang,Ps)
            P2= sts_vector.rotate_around_vector(uR,-ang,Ps)
            P3= sts_vector.rotate_around_vector(uR,0,P+np.array([0,0,30]))
            
            PN=np.vstack((P1,P2,P3))
            F= np.vstack((scene_dat[1],scene_dat[1]+P1.shape[0],scene_dat[1]+2*P1.shape[0]))        
            RS= scene_dat[2]*np.ones(F.shape[0])                
            brx_dat= sts_rcs_caller.gen_em_data(self.sts_vars,PN,F,RS,self.Ant_Dict)            
            np.save(data_folder+'data_'+str(i)+'.npy',brx_dat)
            print(i)
        
        return


    def obj_doppler_accuracy_check(self,data_folder):
        """
        Generates EM data across all sensors / frame
        """
        import sts_vector as sts_vector

        temp= {}
        
        self.sts_vars['UI_SCENE']='CUSTOM'
        
        scale_fact= 0.2
        self.em_gen_em_preamble()
        keyy= self.sts_vars['UI_CUSTOM_SELECTION']
        scene_dat= self.obj_dict[keyy]
        P=  scene_dat[0]*scale_fact
        self.Ant_Dict['Ant_Orig']= np.array([0,scale_fact,0])
        self.sts_vars['fo']= self.sts_vars['UI_FREQUENCY']
        self.recompute_derived_parameters(temp)
            
        Nframes= 256

        vel= np.array([-10,-11,20,21,0,4])

        loc= np.array([[-2,0,20],[2,0,20],[1,0,30],[-3,0,35],[0,0,10],[10,0,15]])
        
        Nobj= vel.size        

        Trepeat= 55e-6        

        F= np.zeros((0,3),dtype='int')
        inx_offset=0
        for j in range(Nobj):
            F= np.vstack((F,scene_dat[1]+inx_offset))
            inx_offset= inx_offset+P.shape[0]
        
        for i in range(Nframes):
            PN= np.zeros((0,3))
            for j in range(Nobj):
                Px= P+loc[j,:]+np.array([0,0,vel[j]])*i*Trepeat
                PN= np.vstack((PN,Px))
                
            RS= scene_dat[2]*np.ones(F.shape[0])                
            brx_dat= sts_rcs_caller.gen_em_data(self.sts_vars,PN,F,RS,self.Ant_Dict)            
            np.save(data_folder+'data_'+str(i)+'.npy',brx_dat)
            print(i)
        
        return


    def obj_build_range_fft_dynamic(self):

        dynamic_rcs_list= ['AUTOMOTIVE','SURVEILLANCE','DRONE']

        self.sts_vars['UI_FRAME_NO']=1

        fre= [79e9,24e9]
        res= ['high','low']
        fov= ['low','high']
        
        temp= {}
        
        
        #   range fft dynamic object building:
        
        print('Begin building dynamic objects tange FFT offline data')
           
        for iframe in range(0,400,1):
            self.sts_vars['UI_FRAME_NO']= iframe
            for dobj in dynamic_rcs_list:
                self.sts_vars['UI_SCENE']= dobj        
                for pfre in fre:
                    self.sts_vars['UI_FREQUENCY']= pfre
                    self.sts_vars['fo']= pfre
                    self.recompute_derived_parameters(temp)
                    for pres in res:
                        self.sts_vars['UI_ANTENNA_RESOLUTION']= pres
                        for pfov in fov:
                            self.sts_vars['UI_FOV']= pfov
                            print(iframe,dobj,pfre,pres,pfov)
                            self.obj_gen_range_fft()
                    
        print('Done building dynamic objects tange FFT offline data')

        return


    def obj_build_range_fft_dynamic_single(self):

        dynamic_rcs_list= ['AUTOMOTIVE']

        self.sts_vars['UI_FRAME_NO']=1

        fre= [79e9]
        res= ['system']
        fov= ['low']
        
        temp= {}
        
        
        #   range fft dynamic object building:
        
        print('Begin building dynamic objects tange FFT offline data')
           
        for iframe in range(0,400,1):
            self.sts_vars['UI_FRAME_NO']= iframe
            for dobj in dynamic_rcs_list:
                self.sts_vars['UI_SCENE']= dobj        
                for pfre in fre:
                    self.sts_vars['UI_FREQUENCY']= pfre
                    self.sts_vars['fo']= pfre
                    self.recompute_derived_parameters(temp)
                    for pres in res:
                        self.sts_vars['UI_ANTENNA_RESOLUTION']= pres
                        for pfov in fov:
                            self.sts_vars['UI_FOV']= pfov
                            print(iframe,dobj,pfre,pres,pfov)
                            self.obj_gen_range_fft()
                    
        print('Done building dynamic objects tange FFT offline data')

        return


    def obj_build_range_fft_custom(self):

        custom_rcs_list= ['Car','Jeep','Cycle','Human','Denis','Mei','Tree','Plant','Sphere','Cylinder','Dome_Light_Tall','Dome_Light_Short']

        self.sts_vars['UI_FRAME_NO']=0

        fre= [79e9,24e9]
        res= ['high','low']
        fov= ['low','high']
        
        temp= {}
        
        #   range fft custom object building:
        
        print('Begin building custom objects tange FFT offline data')
           
        self.sts_vars['UI_SCENE']= 'CUSTOM'
        
        for cobj in custom_rcs_list:
            self.sts_vars['UI_CUSTOM_SELECTION']= cobj        
            for pfre in fre:
                self.sts_vars['UI_FREQUENCY']= pfre
                self.sts_vars['fo']= pfre
                self.recompute_derived_parameters(temp)
                for pres in res:
                    self.sts_vars['UI_ANTENNA_RESOLUTION']= pres
                    for pfov in fov:
                        self.sts_vars['UI_FOV']= pfov
                        print(cobj,pfre,pres,pfov)
                        self.obj_gen_range_fft()
        
        print('Done building custom objects tange FFT offline data')
                
        return
        

    def obj_gen_cal_data(self,Ant_Orig,static_errors):
        """
        Generates EM data across all sensors / frame
        """

        self.cal_gen_em_preamble()
        
        keyy= self.sts_vars['UI_CUSTOM_SELECTION']
        scene_dat= self.obj_dict[keyy]
        P=  scene_dat[0]*0.15+np.array([0,5.18-0.15,0])
#        P=  scene_dat[0]

        F=  scene_dat[1]
        RS= scene_dat[2]*np.ones(F.shape[0])            
        self.Ant_Dict['Ant_Orig']= Ant_Orig
                
        brx_dat= sts_rcs_caller.gen_em_data(self.sts_vars,P,F,RS,self.Ant_Dict)

        brx_dat_err= brx_dat*static_errors[:,:,None]
        
        distx,brxs,brxs_sensor_dBm,brxs_beamfo_dBm= sts_rcs_caller.compute_range_fft(self.sts_vars,brx_dat_err)

        s_range_fft={}
        s_range_fft['distx']= distx
        s_range_fft['brxs']= brxs
        s_range_fft['brxt']= brx_dat        
        s_range_fft['brxs_sensor_dBm']= brxs_sensor_dBm
        s_range_fft['brxs_beamfo_dBm']= brxs_sensor_dBm           

        if (self.sts_vars['En_Plots']=='Y'):
            sts_matplotlib.plot_range_fft_regular(s_range_fft)            
                        
        return s_range_fft


    def obj_gen_recon(self,Ncores):
#       Compute how to split the jobs/core.
    
        Nframes= self.sts_vars['Nframe']

        delta= np.ceil(Nframes/Ncores).astype('int')
        deltalist= np.append(np.repeat(delta,Ncores-1),Nframes-delta*(Ncores-1))
        inx=np.append(0,np.cumsum(deltalist))
        inx_range=zip(inx[0:-1].tolist(),inx[1:].tolist())

        pool = ThreadPool(Ncores)
        print(pool.starmap(self.obj_gen_recon_job,inx_range))        
                        
        return


