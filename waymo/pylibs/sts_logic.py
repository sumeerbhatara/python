# -*- coding: utf-8 -*-
"""
Created on Sun Jul 16 16:30:11 2017

@author: Apu
"""

# Added LFSR with ceil if overflow
# Added Quantizer rule as to be implemeneted

import numpy as np
from scipy.ndimage.filters import uniform_filter1d
from pylibs import sts_logic as stl

def call_PLLSDM(
    fsig,
    iout,
    EN_LFSR,
    EN_X2,
    EN_BYPASS,
    integer_delay_in,
    INT_NHOLD,
    FRAC_NHOLD,
    integerN_in,
    COUNTs):

    fs=1
    datainp_type= 'signint'
    L=25

    INT_NHOLD

    fsigh= np.repeat(fsig[::FRAC_NHOLD],FRAC_NHOLD)

    iouth= np.repeat(iout[::INT_NHOLD],INT_NHOLD)
    
    yout,ynum,efm1_out= stl.call_PLL_SDM_mash111(fsigh,L,fsigh.size,EN_LFSR,datainp_type)

    if (integer_delay_in==0):
        iouth_delayed= np.copy(iouth)
    else:
        iouth_delayed= np.append(np.zeros(integer_delay_in),iouth[:-integer_delay_in]) # delay in time by filling in zeros
        
    Int_tot= integerN_in+ynum*(EN_X2+1)+iouth_delayed
    
    count_4= Int_tot//4
    count_5= Int_tot-4*count_4
        
    fc= 40/COUNTs.sum()
    
    yout_filt= stl.apply_lpf(Int_tot,fc,fs)

    return count_4,count_5,yout_filt


def set_good_colors_markers():
    heco= ['blue','red','magenta','green','cyan','firebrick','indigo','crimson','darkgrey','gold','olive','maroon','rosybrown','peru','deeppink','lime']
    mark= ['o', 'v','^', '<', '>', '8', 's','p','*','h','H','D','d','o','s','1','2','3','4']
    return heco*100,mark*100    


def write_a_vcd_register(i,str_out,stx_out,tskp_TRIG,tdel_TRIG,tdur_TRIG,adrv,regv,pwl_dict_sym):
            
    # write data & addr
    t1= i*tskp_TRIG
    str_out= str_out+'#'+str(t1)+'\n'
    str_out= str_out+'b'+adrv+' '+pwl_dict_sym['addr']+'\n'
    str_out= str_out+'b'+regv+' '+pwl_dict_sym['datain']+'\n'

    # trigger up
    
    t2= t1+tdel_TRIG
    str_out= str_out+'#'+str(t2)+'\n'
    str_out= str_out+str(1)+pwl_dict_sym['trigger']+'\n'

    # trigger down

    t3= t2+tdur_TRIG
    str_out= str_out+'#'+str(t3)+'\n'
    str_out= str_out+str(0)+pwl_dict_sym['trigger']+'\n'

    stx_out= stx_out+str(t1)+' '+adrv+' '+regv+'\n'
    
    return str_out,stx_out


def write_pwl_register(i,pwl_dict_val,pwl_dict_tim,tskp_TRIG,tdel_TRIG,tdur_TRIG,adrv,regv):

    pwl_dict_val['addr'].append(int(adrv,2))
    pwl_dict_val['datain'].append(int(regv,2))
    t1= i*tskp_TRIG
    
    pwl_dict_tim['addr'].append(t1)
    pwl_dict_tim['datain'].append(t1)

    pwl_dict_val['adcclk'].append(1)
    pwl_dict_tim['adcclk'].append(t1+3)
    pwl_dict_val['adcclk'].append(0)
    pwl_dict_tim['adcclk'].append(t1+7)
            
    t2= t1+tdel_TRIG
    t3= t2+tdur_TRIG
    
    pwl_dict_val['trigger'].append(1)
    pwl_dict_tim['trigger'].append(t2)
    pwl_dict_val['trigger'].append(0)
    pwl_dict_tim['trigger'].append(t3)

    return


def array_to_pwl(tl,xl,fname):

    t= np.array(tl)
    x= np.array(xl)
    
    N= t.size
    
    delta= 0.05

    xx= np.repeat(x,2)
    tt= np.repeat(t,2)    
    tp= np.append(tt[1:],t[-1]*1.5)
    
    td= np.append(0,np.tile(np.array([-delta,+delta]),N))
    
    tval= td[0:-1]+tp
    fval= xx

    print(tval.shape,fval.shape)
    A= np.vstack((tval,fval)).T    
    
    np.savetxt(fname,A,fmt='%d')
    
    return A


def dump_vcd_headers(tb_name,vcd_reg,vcd_sym):
            
    vcd_part1= '$comment\nTOOL:	simvision	12.20-s029\n$end\n\n$date\n    Feb 03, 2014 20:24:27\n$end\n\n$timescale\n    1ns\n$end\n\n$scope module '+tb_name+' $end\n'

    reg_list=[]
    wir_list=[]

    for i in range(len(vcd_reg)):
        p= vcd_reg[i].strip() 
        if ('[' in p):
            reg_list.append(p)
        else:
            wir_list.append(p)
            
    Nreg= len(reg_list)
    Nwir= len(wir_list)
            
    var_line='\n'
            
    for i in range(len(vcd_reg)):
        p= vcd_reg[i].strip() 
        if ('[' in p):
            n1=vcd_reg[i].index('[')
            n2=vcd_reg[i].index(']')
            reg_list_name= vcd_reg[i][0:n1]
            reg_list_widt= vcd_reg[i][n1:n2+1]
            reg_list_nos= vcd_reg[i][n1+1:n2].split(':')
            bus_width= int(reg_list_nos[0])-int(reg_list_nos[1])+1
            #bus_width_report.append(bus_width)            
            var_line=var_line+'$var reg '+ str(bus_width) +' '+ vcd_sym[i] +' '+ reg_list_name +' '+reg_list_widt +' $end\n'
        else:                        
            var_line=var_line+'$var wire '+ str(1) +' '+ vcd_sym[i] +' '+ vcd_reg[i] +' $end\n'
        
                
    vcd_part3='$upscope $end\n\n$enddefinitions $end\n#0\n$dumpvars\n'
    
    vcd_parts=vcd_part1+var_line+vcd_part3
    print(vcd_parts)
    
    file = open('vcd_data_'+tb_name, 'w')
    file.write(vcd_parts)
    file.close()
    
    # Creatye VCD Info file:
    
    vcd_infoPart1= '.scope module '+tb_name+'\n.hier	1 \n'
    
    var_line='\n'
    
    for i in range(Nwir):
        var_line=var_line+'.in '+wir_list[i]+'\n'
    
    for i in range(Nreg):
        var_line=var_line+'.in '+reg_list[i]+'\n'
    
    vcd_infoPart3= '.vih	1.0 \n.vil	0.0 \n.vol	0.00001 \n.voh	1.0 \n'
    
    p1= vcd_infoPart1+var_line+vcd_infoPart3
    
    var_line='\n'
    
    for i in range(len(vcd_reg)):
        var_line=var_line+'.tfall 0.1 '+vcd_reg[i]+'\n'
        var_line=var_line+'.trise 0.1 '+vcd_reg[i]+'\n'
            
    p2=p1+var_line
    
    print('Info File')
    print(p2)
    
    file = open('vcd_info_'+tb_name, 'w')
    file.write(p2)
    file.close()
    
    return 


def write_a_register_decimal(i,str_out,tskp_TRIG,tdel_TRIG,tdur_TRIG,adrv,regv,vcd_sym):
            
    # write data & addr
    t1= i*tskp_TRIG
    str_out= str_out+'#'+str(t1)+'\n'
    str_out= str_out+'b'+adrv+' '+vcd_sym[0]+'\n'
    str_out= str_out+'b'+regv+' '+vcd_sym[1]+'\n'

    # trigger up
    
    t2= t1+tdel_TRIG
    str_out= str_out+'#'+str(t2)+'\n'
    str_out= str_out+str(1)+vcd_sym[2]+'\n'

    # trigger down

    t3= t2+tdur_TRIG
    str_out= str_out+'#'+str(t3)+'\n'
    str_out= str_out+str(0)+vcd_sym[2]+'\n'
    
    return str_out


def write_a_register(i,str_out,tskp_TRIG,tdel_TRIG,tdur_TRIG,adrv,regv,vcd_sym):
            
    # write data & addr
    t1= i*tskp_TRIG
    str_out= str_out+'#'+str(t1)+'\n'
    str_out= str_out+'b'+adrv+' '+vcd_sym[0]+'\n'
    str_out= str_out+'b'+regv+' '+vcd_sym[1]+'\n'

    # trigger up
    
    t2= t1+tdel_TRIG
    str_out= str_out+'#'+str(t2)+'\n'
    str_out= str_out+str(1)+vcd_sym[2]+'\n'

    # trigger down

    t3= t2+tdur_TRIG
    str_out= str_out+'#'+str(t3)+'\n'
    str_out= str_out+str(0)+vcd_sym[2]+'\n'
    
    return str_out


def create_fg_test_cases_variable_file(fname,finit,FSTART,FSTOP,STEPs,COUNTs,NCHIRPS,BWMODE,EN_STEP_COUNTER,EN_FSK,FSK_LEV,SYNCH_MODE):
    
    var_name_list=[
    'pvfg_ndiv',
    'pvfmax',
    'pvfmin',
    'pvfnom',
    'pvFSK_L0',
    'pvFSK_L1',
    'pvnsteph',
    'pvnstepq',
    'pfref',
    'NB',
    'pvncd',
    'pvnch',
    'pvnchirps',
    'pvncq',
    'pvncu',
    'pvnstepd',
    'pvnstepu',
    'pvBWMODE',
    'pvEN_STEP_COUNTER',
    'pvEN_FSK',
    'pvSync_Mode'
    ]
    
    var_value_list=[1,FSTOP,FSTART,finit,FSK_LEV[0],FSK_LEV[1],STEPs[1],STEPs[3],100e6,24,COUNTs[2],COUNTs[1],NCHIRPS,COUNTs[3],COUNTs[0],STEPs[2],STEPs[0],BWMODE,EN_STEP_COUNTER,EN_FSK,SYNCH_MODE]
    
    Nvar= len(var_name_list)
    
    headerx='savedComponent = (let'+'\n'+'('
    
    for i in range(Nvar):
            headerx=headerx+'tmp'+str(i+1)+' '
    
    headerx= headerx+')\n'
    
    tailx='list('
    
    for i in range(Nvar):
            tailx=tailx+'tmp'+str(i+1)+' '
    
    tailx= tailx+')\n'
            
    accvar= headerx
    
    for i in range(Nvar):
        s= str(i+1)
    
        tmpx= 'tmp'+s
        varname= var_name_list[i]
        varvalu= var_value_list[i]
    
        eachvar='(unless '+tmpx+'\n'+tmpx+' = make_sevVariableStruct()'+'\n'+')'+'\n'+'(unless '+tmpx+'\n'+tmpx+' = (ncons nil)'+'\n'+')'+'\n'+tmpx+'->name = "'+varname+'"'+'\n'+tmpx+'->expression = "'+str(varvalu)+'"'+'\n'+tmpx+'->index = '+s+'\n\n'
        
        accvar=accvar+eachvar    
        #print(accvar)
    
    
    vartot= accvar+tailx+')' 
        
    file = open(fname, 'w')
    file.write(vartot)
    file.close()
  
    return


def write_time_series(str2wrt,wir_symb,wir_list):

    strx='\n'
    N= len(str2wrt)
    strval= str2wrt[1]
    inx= wir_list.index(str2wrt[0])
    for i in range(0,N-2,1):
        strx= strx+'#'+str(str2wrt[i+2])+'\n'
        strval= 1-strval
        strx= strx+str(strval)+wir_symb[inx]+'\n'    

    return strx       

    
def dump_vcd(tb_name,fname):

    import re
    
    sym_offs= 33
        
    vcd_part1= '$comment\nTOOL:	simvision	12.20-s029\n$end\n\n$date\n    Feb 03, 2014 20:24:27\n$end\n\n$timescale\n    1ns\n$end\n\n$scope module '+tb_name+' $end\n'
    
    # Read port list:
        
    with open(fname) as myfile:
        container = myfile.read()
    
    content= re.sub('[ \t]+', ' ',container)
        
    p=[line for line in content.split('\n') if line.strip() != '']
    
    reg_list=[]
    wir_list=[]
    reg_type=[]
        
    for i in range(len(p)):
        q=p[i].strip().split(' ')
        if ('[' in q[0]):
            reg_list.append(q[0])
            reg_type.append(q[1])
        else:
            wir_list.append(q[0])
            
    Nreg= len(reg_list)
    Nwir= len(wir_list)
    
    var_line='\n'

    wir_symb=[]
    for i in range(Nwir):
        wir_symb.append(chr(i+sym_offs))

    reg_symb=[]
    for i in range(Nreg):
        reg_symb.append(chr(i+sym_offs+Nwir))
        
    
    for i in range(Nwir):           
        var_line=var_line+'$var wire '+ str(1) +' '+ wir_symb[i] +' '+ wir_list[i] +' $end\n'
    
    bus_width_report= []
    for i in range(len(reg_list)):
        n1=reg_list[i].index('[')
        n2=reg_list[i].index(']')
        reg_list_name= reg_list[i][0:n1]
        reg_list_widt= reg_list[i][n1:n2+1]
        reg_list_nos= reg_list[i][n1+1:n2].split(':')
        bus_width= int(reg_list_nos[0])-int(reg_list_nos[1])+1
        bus_width_report.append(bus_width)            
        var_line=var_line+'$var reg '+ str(bus_width) +' '+ reg_symb[i] +' '+ reg_list_name +' '+reg_list_widt +' $end\n'
    
    
    vcd_part3='$upscope $end\n\n$enddefinitions $end\n#0\n$dumpvars\n'
    
    vcd_parts=vcd_part1+var_line+vcd_part3
    print(vcd_parts)
    
    file = open('vcd_data_'+tb_name, 'w')
    file.write(vcd_parts)
    file.close()
    
    # Creatye VCD Info file:
    
    vcd_infoPart1= '.scope module '+tb_name+'\n.hier	1 \n'
    
    var_line='\n'
    
    for i in range(Nwir):
        var_line=var_line+'.in '+wir_list[i]+'\n'
    
    for i in range(Nreg):
        var_line=var_line+'.in '+reg_list[i]+'\n'
    
    vcd_infoPart3= '.vih	1.0 \n.vil	0.0 \n.vol	0.00001 \n.voh	1.0 \n'
    
    p1= vcd_infoPart1+var_line+vcd_infoPart3
    
    var_line='\n'
    
    for i in range(Nwir):
        var_line=var_line+'.tfall 0.1 '+wir_list[i]+'\n'
        var_line=var_line+'.trise 0.1 '+wir_list[i]+'\n'
    
    for i in range(Nreg):
        var_line=var_line+'.tfall 0.1 '+reg_list[i]+'\n'
        var_line=var_line+'.trise 0.1 '+reg_list[i]+'\n'
    
    
    p2=p1+var_line
    
    print('Info File')
    print(p2)
    
    file = open('vcd_info_'+tb_name, 'w')
    file.write(p2)
    file.close()
    
    return reg_list,wir_list,bus_width_report,reg_type,wir_symb,reg_symb



def pllsdm_case_builder(casex):
# 0: Normal - all zeros
#1: LFSR on
#2: EN_X2 on
#3: LFSR & EN_X2 on
#4: EN_BYPASS=0
#5: FRA_NHOLD=INT_NHOLD=16
#6: integer_delay_in=3
 
    if (casex==0):
        EN_LFSR=0
        EN_X2=0
        EN_BYPASS=0
        integer_delay_in=0
        INT_NHOLD=1
        FRAC_NHOLD=1
        integerN_in=135
    elif(casex==1):
        EN_LFSR=1
        EN_X2=0
        EN_BYPASS=0
        integer_delay_in=0
        INT_NHOLD=1
        FRAC_NHOLD=1
        integerN_in=89        
    elif(casex==2):
        EN_LFSR=0
        EN_X2=1
        EN_BYPASS=0
        integer_delay_in=0
        INT_NHOLD=1
        FRAC_NHOLD=1
        integerN_in=166        
    elif(casex==3):
        EN_LFSR=1
        EN_X2=1
        EN_BYPASS=0
        integer_delay_in=0
        INT_NHOLD=1
        FRAC_NHOLD=1
        integerN_in=105 
    elif(casex==4):
        EN_LFSR=0
        EN_X2=0
        EN_BYPASS=1
        integer_delay_in=0
        INT_NHOLD=1
        FRAC_NHOLD=1
        integerN_in=105 
    elif(casex==5):
        EN_LFSR=0
        EN_X2=0
        EN_BYPASS=0
        integer_delay_in=0
        INT_NHOLD=16
        FRAC_NHOLD=16
        integerN_in=135 
    elif(casex==6):
        EN_LFSR=0
        EN_X2=0
        EN_BYPASS=0
        integer_delay_in=3
        INT_NHOLD=1
        FRAC_NHOLD=1
        integerN_in=135 
        
    return EN_LFSR,EN_X2,EN_BYPASS,integer_delay_in,INT_NHOLD,FRAC_NHOLD,integerN_in

    
def funcgen_case_builder(casex,FG_Synced):

    EN_FSK=0
    EN_STEP_COUNTER=0
        
    NB=24

    if (FG_Synced==1):
        NCHIRPS=1
    else:
        NCHIRPS=3        

    FSK_LEV= np.array([+15330*32//8,-15330*32//4])
 
    if (casex==0):
        finit= -(2**NB-1)
        iinit= 0
        STEPU= 15330*32
        NCU= 256
        STEPD= -STEPU*32
        NCD= np.abs((NCU*STEPU)//STEPD)
        STEPH= 0
        NCH= 32
        STEPQ= 0
        NCQ= 100
        BWMODE=2
    elif (casex==1):
        finit= +(2**NB-1)
        iinit= 0
        STEPU= -15330*32
        NCU= 256
        STEPD= -STEPU//4
        NCD= np.abs((NCU*STEPU)//STEPD)
        STEPH= 0
        NCH= 40
        STEPQ= 0
        NCQ= 100
        BWMODE=2  
    elif (casex==2):
        finit= 0
        iinit= 0
        STEPU= 15330*32
        NCU= 256
        STEPD= -STEPU
        NCD= np.abs((NCU*STEPU)//STEPD)
        STEPH= 0
        NCH= 32
        STEPQ= 10
        NCQ= 100
        BWMODE=1
    elif (casex==3):
        finit= 0
        iinit= 0
        STEPU= -13330*32
        NCU= 256
        STEPD= -STEPU*8
        NCD= np.abs((NCU*STEPU)//STEPD)
        STEPH= 0
        NCH= 0
        STEPQ= 10
        NCQ= 100
        BWMODE=1
    elif (casex==4):
        finit= -(2**NB-1)
        iinit= 0
        STEPU= 15330*32
        NCU= 256
        STEPH= -STEPU*32
        NCH= np.abs((NCU*STEPU)//STEPH)
        STEPD= 15330*64
        NCD= 128
        STEPQ= -STEPD*16
        NCQ= np.abs((NCD*STEPD)//STEPQ)
        BWMODE=2
    elif (casex==5):
        finit= +(2**NB-1)
        iinit= 0
        STEPU= -15330*32
        NCU= 256
        STEPH= -STEPU*32
        NCH= np.abs((NCU*STEPU)//STEPH)
        STEPD= -15330*64
        NCD= 64
        STEPQ= -STEPD*16
        NCQ= np.abs((NCD*STEPD)//STEPQ)
        BWMODE=2
    elif (casex==6):
        finit= -(2**NB-1)
        iinit= 0
        STEPU= 15330*32
        NCU= 256
        STEPH= -STEPU*1
        NCH= np.abs((NCU*STEPU)//STEPH)
        STEPD= 15330*64
        NCD= 128
        STEPQ= -STEPD*1
        NCQ= np.abs((NCD*STEPD)//STEPQ)
        BWMODE=2
    elif (casex==7):
        finit= +(2**NB-1)
        iinit= 0
        STEPU= -15330*32
        NCU= 256
        STEPH= -STEPU*1
        NCH= np.abs((NCU*STEPU)//STEPH)
        STEPD= -15330*16
        NCD= 128
        STEPQ= -STEPD*1
        NCQ= np.abs((NCD*STEPD)//STEPQ)
        BWMODE=2
    elif (casex==8):
        finit= -(2**NB-1)
        iinit= 0
        STEPU= 2048*8
        NCU= 512*3
        STEPH= 0
        NCH= 0
        STEPD= -STEPU
        NCD= NCU
        STEPQ= 0
        NCQ= 100
        BWMODE=2
    elif (casex==9):
        finit= +(2**NB-1)
        iinit= 0
        STEPU= -2048*8
        NCU= 512*3
        STEPH= 0
        NCH= 0
        STEPD= -STEPU
        NCD= NCU
        STEPQ= 0
        NCQ= 100
        BWMODE=2
    elif (casex==10):
        finit= 0
        iinit= 0
        STEPU= 2048*3
        NCU= 128
        STEPH= 0
        NCH= 100
        STEPD= -STEPU
        NCD= NCU
        STEPQ= 0
        NCQ= 50
        BWMODE=1
        EN_FSK=0
        EN_STEP_COUNTER=1
    elif (casex==11):
        finit= +(2**NB-1)
        iinit= 0
        STEPU= -1024*6
        NCU= 128
        STEPH= 0
        NCH= 200
        STEPD= -STEPU
        NCD= NCU
        STEPQ= 0
        NCQ= 10
        BWMODE=2
        EN_FSK=0
        EN_STEP_COUNTER=1
    elif (casex==12):
        finit= -2**23
        iinit= 0
        STEPU= 700
        NCU= 256
        STEPH= 0
        NCH= 0
        STEPD= -STEPU
        NCD= NCU
        STEPQ= 0
        NCQ= 200
        BWMODE=0
        EN_FSK=0
        EN_STEP_COUNTER=1
    elif (casex==13):
        finit= 2**24-1
        iinit= 0
        STEPU= -700
        NCU= 300
        STEPH= 0
        NCH= 0
        STEPD= -STEPU
        NCD= NCU
        STEPQ= 0
        NCQ= 100
        BWMODE=0
        EN_FSK=0
        EN_STEP_COUNTER=1
    elif (casex==14):
        finit= -(2**24-1)
        iinit= 0
        STEPU= 14000*8
        NCU= 256*4
        STEPD= -STEPU*64
        NCD= np.abs((NCU*STEPU)//STEPD)
        STEPH= 0
        NCH= 4
        STEPQ= 0
        NCQ= 100
        BWMODE=2
        FSK_LEV= np.array([+STEPU//8,-STEPU//4])
        EN_FSK=1
        EN_STEP_COUNTER=0
    elif (casex==15):
        finit= +(2**NB-1)
        iinit= 0
        STEPU= -12000*8
        NCU= 256*4
        STEPD= -STEPU*64
        NCD= np.abs((NCU*STEPU)//STEPD)
        STEPH= 0
        NCH= 4
        STEPQ= 0
        NCQ= 100
        BWMODE=2
        FSK_LEV= np.array([-STEPU//8,+STEPU//4])
        EN_FSK=1
        EN_STEP_COUNTER=0
    elif (casex==16):
        finit= -(2**NB-1)
        iinit= 0
        STEPU= 12000*8
        NCU= 128
        STEPD= STEPU
        NCD= 128
        STEPH= 0
        NCH= 128
        STEPQ= 0
        NCQ= 100
        BWMODE=2
        FSK_LEV= np.array([-STEPU//8,+STEPU//4])
        EN_FSK=0
        EN_STEP_COUNTER=0
    elif (casex==17):
        finit= -(2**NB-1)
        iinit= 0
        STEPU= 131070
        NCU= 256
        STEPH= -16776960
        NCH= 2
        STEPD= STEPU//2
        NCD= 256
        STEPQ= -16776960//2
        NCQ=2                
        BWMODE=0
    elif (casex==18):
        finit= 0
        iinit= 0
        STEPU= 6000
        NCU= 2516
        STEPH= 0
        NCH= 0
        STEPD= -75480
        NCD= 200
        STEPQ= 0
        NCQ= 200                
        BWMODE=0
    elif (casex==19):
        finit= 0
        iinit= 0
        STEPU= 14744
        NCU= 1024
        STEPH= 0
        NCH= 0
        STEPD= -14744
        NCD= 1024
        STEPQ= 0
        NCQ= 100                
        BWMODE=0
    elif (casex==20): # FSK
        finit= 0
        iinit= 0
        STEPU= 100
        NCU= 4
        STEPH= 0
        NCH= 2
        STEPD= -100
        NCD= 4
        STEPQ= 0
        NCQ= 10                
        BWMODE=0
        FSK_LEV= np.array([+STEPU//4,-STEPU//4])
        EN_FSK=1
        EN_STEP_COUNTER=0
        NCHIRPS=1
        
    STEPs= np.array([STEPU,STEPH,STEPD,STEPQ])
    COUNTs= np.array([NCU,NCH,NCD,NCQ])

    
    if (BWMODE==0):
        FSTART= -(2**NB-1)
        FSTOP=  +(2**NB-1)
    elif (BWMODE==1):
        FSTART= 0
        FSTOP=  +(2**NB-1)
    elif (BWMODE==2):
        FSTART= -(2**NB-1)
        FSTOP=  +(2**NB-1)   

    return finit,iinit,FSTART,FSTOP,STEPs,COUNTs,NCHIRPS,BWMODE,FSK_LEV,EN_FSK,EN_STEP_COUNTER   
    
        
def gen_iterator(Iterx):
    
    Nvals= [1]+[Iterx[i].size for i in range(len(Iterx))[::-1]]
    Nvalc= np.cumprod(Nvals)    
    k= np.arange(0,Nvalc[-1],1)    
    A= np.zeros((len(Iterx),Nvalc[-1]),dtype='int')    
    for i in range(Nvalc.size-1):
        A[i,:]=np.mod(np.floor(k/Nvalc[i]).astype('int'),Nvals[i+1])
    
    B= np.fliplr(A.T)
    
    H= np.zeros((Nvalc[-1],len(Iterx)))
    for i in range(len(Iterx)):    
        H[:,i]= Iterx[i][B[:,i]]    
    
    return H


def vco_model(fvco,vco_divn,coarse_val,fine_val,ufine_val):
    
    # Gain table: MHz/code

    Gc= 210
    Gf= 40
    Gu= 10

    c_mid= 7.5
    f_mid= 3.5
    u_mid= 3.5
    
        
    vco_running_freq= fvco + (coarse_val-c_mid)*Gc+(fine_val-f_mid)*Gf+(ufine_val-u_mid)*Gu
    
    vco_div_freq= vco_running_freq/vco_divn

    return vco_div_freq


def start_vcon_frefn_source(fratio):

    vcon= np.array([],dtype='int')
    refn= np.array([],dtype='int')
    vcon_level= 0
    vcodscount= 0
    
    for i in range(2*fratio):
        vcon= np.append(vcon,vcon_level)        
        vcon_level=1-vcon_level
        if ((vcodscount<=160)&(vcodscount>=30)):
            refn_level=1
        else:
            refn_level=0
        refn= np.append(refn,refn_level)
        vcodscount += 1
    return vcon,refn


def start_counter(fvco,vco_divn,fref_freq,fref_divn,coarse_val,fine_val,ufine_val):
    
    vco_div_freq= vco_model(fvco,vco_divn,coarse_val,fine_val,ufine_val)
    CACTUAL= np.round(vco_div_freq/(fref_freq/fref_divn)).astype('int')
    vcon,refn= start_vcon_frefn_source(CACTUAL)

    N= refn.size
    i=0
    refn_prev=0
    edgerd=0
    while (edgerd!=1):
        edgerd= refn[i]-refn_prev
        refn_prev= refn[i]
        i +=1     
    
    # Start counting vcon till the next refn edge appears
    
    edger_current=0
    refn_prev=1
    vcon_counter=0
    vcon_prev=0 
       
    while (edgerd==1)&(edger_current!=1):
        edgevd= vcon[i]-vcon_prev
        edger_current= refn[i]-refn_prev
        if (edgevd==1): vcon_counter +=1
        vcon_prev= vcon[i]
        refn_prev= refn[i]
        #print(i)
        i +=1
        if (i>=N):
            vcon,refn= start_vcon_frefn_source(CACTUAL)
            i=0
    return vcon_counter


def sts_lfsr(seed,taps):  
    from operator import xor

    Nb= seed.size
    x= seed
    
    Nseq= 2**Nb-1
    lfsr= np.zeros(Nseq,dtype='int')
    
    for i in range(Nseq):    
        lfsr[i]=x[-1]
        xorin= x[taps[0]-1]        
        for j in range(1,taps.size-1,1):
            xorin= xor(xorin,x[taps[j]-1])
            #print(j,taps[j])
        xtmp= np.append(xorin,x[0:-1])
        x= np.copy(xtmp)

    return lfsr


def dumpinputs(FSTART,FSTOP,STEPU,NCU,NCH,STEPD,NCD,NCQ,NCHIRPS,NIDLE,NFRAMES,BWMODE):

    A= [FSTART,FSTOP,STEPU,NCU,NCH,STEPD,NCD,NCQ,NCHIRPS,NIDLE,NFRAMES,BWMODE]
    L= [25,25,25,12,12,25,12,12,12,12,12,2]
    M= [1,  1, 1, 0, 0, 1, 0, 0, 0, 0, 0,0]

    s=''
    
    for i in range(len(A)):
        if (M[i]==0):
            s= s+stl.convert2bin_as_string(A[i],L[i])+'\n'
        elif (M[i]==1):
            s= s+stl.convert2binsm_as_string(A[i],L[i])+'\n'
            
    return s


def dumpinputs_2scomp(FSTART,FSTOP,STEPU,NCU,NCH,STEPD,NCD,NCQ,NCHIRPS,NIDLE,NFRAMES,BWMODE):

    A= [FSTART,FSTOP,STEPU,NCU,NCH,STEPD,NCD,NCQ,NCHIRPS,NIDLE,NFRAMES,BWMODE]
    L= [25,25,25,12,12,25,12,12,12,12,12,2]
    M= [1,  1, 1, 0, 0, 1, 0, 0, 0, 0, 0,0]

    s=''
    
    for i in range(len(A)):
        if (M[i]==0):
            s= s+stl.convert2bin_as_string(A[i],L[i])+'\n'
        elif (M[i]==1):
            s= s+stl.convert2bin_as_tc_string(A[i],L[i])+'\n'
            
    return s


def wgen_counter(finit,iinit,STEP,iSTEP,UL,LL,NCOUNT,EN_STEP_COUNTER,EN_FSK,FSK_LEV):

    fout= np.zeros(NCOUNT+1,dtype='int')
    iout= np.zeros(NCOUNT+1,dtype='int')
        
    count=0    
    fval= finit
    fval_fsk= finit
    ival= iinit

    fout[count]= fval
    iout[count]= ival
    
    STEPx= STEP

    if (EN_FSK==0):
        STEPx_LU= np.array([STEP,STEP])
        STEPd= STEPx_LU
    elif (EN_FSK==1):
        STEPx_LU= np.array([STEP,0])
        STEPd= STEPx_LU
                      
    while (count<=NCOUNT-1):
        STEPx= STEPx_LU[np.mod(count,2)] # toggles the step selection
        fsk_step= FSK_LEV[np.mod(count,2)]
        fval= fval+STEPx
        fval_fsk= fval+fsk_step*EN_FSK 
        if (fval_fsk>UL): # reset in action
            deltaF= fval_fsk-UL
            fval_fsk= LL+deltaF
            fval= fval_fsk-fsk_step*EN_FSK
            ival= ival+iSTEP            
        elif (fval_fsk<LL):
            deltaF= fval_fsk-LL
            fval_fsk= UL+deltaF
            fval= fval_fsk-fsk_step*EN_FSK
            ival= ival-iSTEP  
        count +=1
        fout[count]= fval_fsk
        iout[count]= ival
        STEPx_LU= STEPx_LU+STEPd*EN_STEP_COUNTER
    
    return fout,iout,fval_fsk,fval,ival


def wgen_counter_old(finit,iinit,STEP,iSTEP,UL,LL,NCOUNT,EN_STEP_COUNTER,EN_FSK,FSK_LEV):

    fout= np.zeros(NCOUNT+1,dtype='int')
    iout= np.zeros(NCOUNT+1,dtype='int')
        
    count=0    
    fval= finit
    fval_fsk= finit
    ival= iinit

    fout[count]= fval
    iout[count]= ival
    
    STEPx= STEP

    if (EN_FSK==0):
        STEPx_LU= np.array([STEP,STEP])
        STEPd= STEPx_LU
    elif (EN_FSK==1):
        STEPx_LU= np.array([STEP,0])
        STEPd= STEPx_LU
                
    if (STEP>=0):        
        while (count<=NCOUNT-1):
            STEPx= STEPx_LU[np.mod(count,2)] # toggles the step selection
            fsk_step= FSK_LEV[np.mod(count,2)]
            fval= fval+STEPx
            fval_fsk= fval+fsk_step*EN_FSK 
            if (fval_fsk>UL): # reset in action
                deltaF= fval_fsk-UL
                fval_fsk= LL+deltaF
                fval= fval_fsk-fsk_step*EN_FSK
                ival= ival+iSTEP            
            count +=1
            fout[count]= fval_fsk
            iout[count]= ival
            STEPx_LU= STEPx_LU+STEPd*EN_STEP_COUNTER
    elif (STEP<0):
        while (count<=NCOUNT-1):
            STEPx= STEPx_LU[np.mod(count,2)] # toggles the step selection
            fsk_step= FSK_LEV[np.mod(count,2)]
            fval= fval+STEPx
            fval_fsk= fval+fsk_step*EN_FSK       
            if (fval_fsk<LL):
                deltaF= fval_fsk-LL
                fval_fsk= UL+deltaF
                fval= fval_fsk-fsk_step*EN_FSK
                ival= ival-iSTEP            
            count +=1
            fout[count]= fval_fsk
            iout[count]= ival        
            STEPx_LU= STEPx_LU+STEPd*EN_STEP_COUNTER
    
    return fout,iout,fval_fsk,fval,ival


def fungen_generic(finit,iinit,FSTART,FSTOP,STEPs,COUNTs,NCHIRPS,BWMODE,EN_STEP_COUNTER,EN_FSK,FSK_LEV):

#   unzipping the list to get individual parameters:

    if (EN_FSK==1):
        COUNTs= 2*COUNTs
        
    Ntot= np.sum(COUNTs)*NCHIRPS
    fout= np.zeros(Ntot,dtype='int')
    iout= np.zeros(Ntot,dtype='int')

#   int step size

    if (BWMODE==0):
        int_step=0
    elif(BWMODE==1):
        int_step=1        
    elif(BWMODE==2):
        int_step=2        

    UL= FSTOP
    LL= FSTART
    
#   Ramp up

    fval= finit
    ival= iinit
    count_offset=0
            
    for i in range(NCHIRPS):
        for j in range(STEPs.size):
            #print(i,j)
            STEP= STEPs[j]
            COUNT= COUNTs[j]    
            foutx,ioutx,fval_fsk,fval,ival= stl.wgen_counter(fval,ival,STEP,int_step,UL,LL,COUNT,EN_STEP_COUNTER,EN_FSK,FSK_LEV)
            print(COUNT,foutx.size)            
            fout[count_offset:count_offset+COUNT]= foutx[0:-1]
            iout[count_offset:count_offset+COUNT]= ioutx[0:-1]
            count_offset= count_offset+COUNT

    if (EN_FSK==1): # fix missing leading sample error
        fout= np.append(finit,fout)
        iout= np.append(iinit,iout)
                                
    return fout,iout

        
def fungen_wbmode(FSTART,FSTOP,STEPU,NCU,NCH,STEPD,NCD,NCQ,NCHIRPS,NIDLE,NFRAMES,BWMODE):

    Ntot= NCU+NCH+NCD+NCQ
    fout= np.zeros(Ntot,dtype='int')
    iout= np.zeros(Ntot,dtype='int')

#   int step size

    if (BWMODE==0):
        int_step=0
    elif(BWMODE==1):
        int_step=1        
    elif(BWMODE==2):
        int_step=2        

#   Ramp up

    fval= FSTART
    ival= 0    
    count=0
    fout[count]= fval
    iout[count]= ival
    
    while (count<=NCU-1):
        fval= fval+STEPU
        
        if (fval>FSTOP):
            deltaF= fval-FSTOP
            fval= FSTART+deltaF
            ival= ival+int_step            
        count +=1
        fout[count]= fval
        iout[count]= ival
        
#   Ramp hold

    count_offset= NCU
    count= 0    
    while (count<=NCH-1):
        fval= fval+STEPU*0
        count +=1
        fout[count_offset+count]= fval
        iout[count_offset+count]= ival

#   Ramp down

    count_offset= NCU+NCH
    count= 0    
    while (count<=NCD-1):
        fval= fval-STEPD
        if (fval<FSTART):
            deltaF= FSTART-fval
            fval= FSTOP-deltaF
            ival= ival-int_step 
        count +=1
        fout[count_offset+count]= fval
        iout[count_offset+count]= ival

#   Ramp quiet

    count_offset= NCU+NCH+NCD
    count= 0    
    while (count<=NCQ-2):
        fval= fval-STEPD*0
        count +=1
        fout[count_offset+count]= fval
        iout[count_offset+count]= ival

    frac_frame_out= np.tile(np.append(np.tile(fout,NCHIRPS),np.zeros(NIDLE,dtype='int')+FSTART),NFRAMES)
    intx_frame_out= np.tile(np.append(np.tile(iout,NCHIRPS),np.zeros(NIDLE,dtype='int')+0),NFRAMES)
        
    return fout,frac_frame_out,intx_frame_out
    

def gen_lfsr():
    
    from scipy.signal import max_len_seq
    
    x=((max_len_seq(20,taps=[20,3,0])[0]-0.5)*2).astype('int')

    Nb=2
    N= x.size

    lfsr_val= np.zeros((N,Nb),dtype='int')

    for i in range(N):
        lfsr_val[i,:]= stl.a2d(x[i],Nb)
    
    return lfsr_val
    
def save_input_stimulus(fsig,Nb,fname,length):
    
    xin= np.zeros((length,Nb),dtype='int')
    
    for i in range(length):
        xin[i,:]= a2d(fsig[i],Nb)    
    
    np.savetxt(fname,xin,fmt='%d')
        
    return xin

def SDM_EFM(xin,xstate,Nb):
    
    xe= add2numsm_fs(xin,xstate)
    co,yF= SDM_Quantizer_Digital(xe,Nb)        
    xd= sub2numsm(xe,yF)  # 1 MSB is dropped in next step
    
    if (xd.size==Nb):
        xdd= xd
    elif (xd.size==(Nb+1)):
#        xdd= xd[0:-1]        
        xdd= np.hstack((xd[0],xd[2:]))        
        
    return xdd,co,xe


def call_PLL_SDM_mash111(x,Nb,length,en_lfsr,datainp_type):

#   LFSR generation:

    lfsr_val_temp= gen_lfsr()
        
    if (en_lfsr==1):
        lfsr_val= lfsr_val_temp
    else:
        lfsr_val= lfsr_val_temp*0        
        
#   SDM flops initilization
    
    xinitF= 0.5    
    xstate= np.zeros((3,Nb),dtype='int')    
    xstate[0]= a2d(xinitF,Nb)
    xstate[1]= a2d(xinitF,Nb)
    xstate[2]= a2d(xinitF,Nb)
    
    print(xstate[0])

#   SDM output combiner initilization

    Nsdmo= 4
    xinitS= 0.0    
    co3_delay= a2d(xinitS,Nsdmo)
    yout23_delay= a2d(xinitS,Nsdmo)
    yout= np.zeros((length,Nsdmo),dtype='int')        
    ynum= np.zeros(length,dtype='int')        
    efm1_out= np.zeros((length,Nb),dtype='int')   
    
#   SDM loop section
       
    for i in range(length):

        if (datainp_type=='frac'):
            xin= a2d(x[i],Nb)
        elif(datainp_type=='signint'):
            xin= convert2binsm_fixed_width(x[i],Nb)
            
        xin_dither= add2numsm(xin,lfsr_val[i,:])

        if (xin_dither.size==Nb+1):
            xin_dither= xin             
                    
        xd1,co1,xe1= SDM_EFM(xin_dither,xstate[0],Nb)
        xd2,co2,xe2= SDM_EFM(xd1,xstate[1],Nb)
        xd3,co3,xe3= SDM_EFM(xd2,xstate[2],Nb)
        
        efm1_out[i,:]= xd1        
                
        co3dif= sub2numsm(co3,co3_delay)
        yout23= add2numsm(co2,co3dif)
    
        co1d= sub2numsm(yout23,yout23_delay)
        yo= add2numsm(co1,co1d)

        #print(i,yo.shape)
                
        yout[i,:]=yo
       
        xstate[0]= np.copy(xd1)
        xstate[1]= np.copy(xd2)
        xstate[2]= np.copy(xd3)
        
        co3_delay= co3
        yout23_delay=yout23
        ynum[i]= evalmynumsm(yo)
    
    return yout,ynum,efm1_out


def padzeros(x,Nbits):
    y= np.hstack((x[0],np.zeros(Nbits-x.size,dtype='int'),x[1:]))
    return y

def add2numsm(x,y):
#   Add 2 signed magnitud number       
    
    sin1= x[0]
    sin2= y[0]    
    num1= x[1:]
    num2= y[1:]    

    vnm1= evalmynum(num1)
    vnm2= evalmynum(num2)
                
    if (sin1==sin2):
        numsum= add2numbase(num1,num2)        
        tot= np.append(sin1,numsum)
    else:
        if (vnm1>=vnm2):
            numsum= sub2numbase(num1,num2)        
            tot= np.append(sin1,numsum)
        else:
            numsum= sub2numbase(num2,num1)        
            tot= np.append(sin2,numsum)
    
#    val= evalmynumsm(tot)

    return tot


def add2numsm_fs(x,y):
#   Add 2 signed magnitud number with word size fied to max input size +1     

    N= max(x.size,y.size)
    
    sin1= x[0]
    sin2= y[0]    
    num1= x[1:]
    num2= y[1:]    

    vnm1= evalmynum(num1)
    vnm2= evalmynum(num2)
                
    if (sin1==sin2):
        numsum= add2numbase(num1,num2)        
        tot= np.append(sin1,numsum)
    else:
        if (vnm1>=vnm2):
            numsum= sub2numbase(num1,num2)        
            tot= np.append(sin1,numsum)
        else:
            numsum= sub2numbase(num2,num1)        
            tot= np.append(sin2,numsum)
    
#    val= evalmynumsm(tot)

    if (tot.size==N):
        tof= np.hstack((tot[0],np.zeros(1,dtype='int'),tot[1:]))
    else:
        tof= tot
        
    return tof


def sub2numsm(x,y):
#   Sub 2 signed magnitud number 

    yf= np.append(1-y[0],y[1:])
    tot= add2numsm(x,yf)
    
    return tot
 

def evalmynum(x):
    sumx=0
    weight=1
    for i in range(x.size):
        sumx= sumx+weight*x[-1-i]
        weight *=2
    return sumx


def evalmynumsm(x):
    sumx=0
    weight=1
    for i in range(x.size-1):
        sumx= sumx+weight*x[-1-i]
        weight *=2

    if (x[0]==0):
        sumf= +sumx    
    else:
        sumf= -sumx
        
    return sumf


def add2numbase(x,y):

#   Equalize the bit widths

    Nx= x.size
    Ny= y.size
    
    if (Nx>Ny):
        y= np.hstack((np.zeros(Nx-Ny),y))
        N= Nx
    elif (Nx<Ny):
        x= np.hstack((np.zeros(Ny-Nx),x))
        N= Ny
    else:
        N= Nx        
        
    sumx= 0
    cari= 0
    tot= np.zeros(N+1).astype('int')
    
    for i in range(N):
        sumx= x[-1-i]+y[-1-i]+cari
        if (sumx<2):
            cari=0
            tot[i]=sumx            
        elif (sumx==2):
            cari=1
            tot[i]=0
        elif (sumx==3):
            cari=1
            tot[i]=1

    if (cari==1):
        tot[-1]= cari
        totx= np.flipud(tot)
    else:
        totx= np.flipud(tot[0:-1])
        
#    tots= ''.join(totx.astype('str'))
#    totv= np.int('0b'+tots,2)                

    return totx


def add2numbase_ignore_carry(x,y):

#   Equalize the bit widths

    Nx= x.size
    Ny= y.size
    
    if (Nx>Ny):
        y= np.hstack((np.zeros(Nx-Ny),y))
        N= Nx
    elif (Nx<Ny):
        x= np.hstack((np.zeros(Ny-Nx),x))
        N= Ny
    else:
        N= Nx        
        
    sumx= 0
    cari= 0
    tot= np.zeros(N+1).astype('int')
    
    for i in range(N):
        sumx= x[-1-i]+y[-1-i]+cari
        if (sumx<2):
            cari=0
            tot[i]=sumx            
        elif (sumx==2):
            cari=1
            tot[i]=0
        elif (sumx==3):
            cari=1
            tot[i]=1

    totx= np.flipud(tot[0:-1])
        
#    tots= ''.join(totx.astype('str'))
#    totv= np.int('0b'+tots,2)                

    return totx



def to_2s_complement(x):
    
    totx= add2numbase_ignore_carry(np.abs(1-x),np.array([1]))    
    
    return totx


def sub2numbase(x,y):

    Nx= x.size
    Ny= y.size
    
    if (Nx>Ny):
        y= np.hstack((np.zeros(Nx-Ny,dtype='int'),y))
    elif (Nx<Ny):
        x= np.hstack((np.zeros(Ny-Nx,dtype='int'),x))
   
    y2s= to_2s_complement(y)

    totx=add2numbase_ignore_carry(x,y2s)

#    tots= ''.join(subx.astype('str'))
#    totv= np.int('0b'+tots,2)                

    return totx    


def convert2bin(n):
    x= bin(n)[2:]
    xbin= np.array(list(map(int,x)))   
    return xbin


def convert2binsm(n):
    x= bin(np.abs(n))[2:]
    xbin= np.array(list(map(int,x)))

    if (n>=0):
        sb= 0
    else:
        sb=1    
    xbins= np.append(sb,xbin)
        
    return xbins


def convert2binsm_fixed_width(n,NB):
    x= bin(np.abs(n))[2:]

    Nlen= len(x)
    
    y= '0'*(NB-Nlen-1)+x

    xbin= np.array(list(map(int,y)))

    if (n>=0):
        sb= 0
    else:
        sb=1    
    xbins= np.append(sb,xbin)
        
    return xbins



def convert2bin_as_string(n,NB):
    x= bin(np.abs(n))[2:]

    if (len(x)<NB):
        y='0'*(NB-len(x))
    else:
        y=''
    
    xbins= y+x
        
    return xbins


def convert2binsm_as_string(n,NB):
    x= bin(np.abs(n))[2:]

    if (len(x)<(NB-1)):
        y='0'*((NB-1)-len(x))
    else:
        y=''
    
    if (n>=0):
        sb= '0'
    else:
        sb= '1'    
    xbins= sb+y+x
        
    return xbins


def convert2bin_as_tc(n,NB):
    x= bin(np.abs(n))[2:]

    if (len(x)<(NB-1)): 
        y='0'*((NB)-len(x))+x
    else:
        y= '0'+x

    xnum= np.array(list(map(int,y)))
    if (n<0):    
        totx= add2numbase(np.abs(1-xnum),np.array([1]))
    else:
        totx= np.copy(xnum)
                
    return totx


def convert2bin_as_tc_string(n,NB):
    x= bin(np.abs(n))[2:]

    if (len(x)<(NB-1)): 
        y='0'*((NB)-len(x))+x
    else:
        y= '0'+x

    xnum= np.array(list(map(int,y)))
    if (n<0):    
        totx= add2numbase(np.abs(1-xnum),np.array([1]))
    else:
        totx= np.copy(xnum)

    tots= ''.join(totx.astype(str))
                
    return tots


def a2d(x,Nb):

    sf= 2**(Nb-1)-1    
    xint= np.round(x*sf).astype('int')

    if (xint>sf):
        xint= sf
    elif (xint<-sf):
        xint= -sf
            
    xbins= convert2binsm(xint)

    N= xbins.size
    
    if (N<Nb):
        xfull= np.hstack((xbins[0],np.zeros(Nb-N,dtype='int'),xbins[1:]))
    else:
        xfull = np.copy(xbins)        
    return xfull


def SDM_Quantizer(u,Nb):
    
    th= 2**(Nb-2)
    
    uval= evalmynumsm(u)    

    H= np.array([0,0,0,1])
    M= np.array([0,0,0,0])
    L= np.array([1,0,0,1])

    HF= np.append(0,np.ones(Nb-1,dtype='int'))
    MF= np.append(0,np.zeros(Nb-1,dtype='int'))
    LF= np.append(1,np.ones(Nb-1,dtype='int'))

        
    if (uval >= +th):
        y= H
        yF= HF
    elif (uval >= -th):
        y = M
        yF= MF
    else:
        y = L
        yF= LF

    return y,yF



def SDM_Quantizer_Digital(u,Nb):
    
    th= 1

    uj= np.array([u[0],u[1],u[2]])
    
    uval= evalmynumsm(uj)    

    H= np.array([0,0,0,1])
    M= np.array([0,0,0,0])
    L= np.array([1,0,0,1])

    HF= np.append(0,np.ones(Nb-1,dtype='int'))
    MF= np.append(0,np.zeros(Nb-1,dtype='int'))
    LF= np.append(1,np.ones(Nb-1,dtype='int'))

        
    if (uval >= +th):
        y= H
        yF= HF
    elif (uval == 0):
        y = M
        yF= MF
    else:
        y = L
        yF= LF

    return y,yF


def apply_lpf(pinp,fc,fs):
    from scipy import signal    
    wn= fc/(fs/2)        
    b, a= signal.butter(4, wn, btype='low', analog=False)
    pout= signal.lfilter(b, a, pinp)    

    return pout


def gen_upsweep(BW,BWMAX,fs,T):
    
    bwratio= BW/BWMAX

#   No of samples at which the curve cuts BWMAX

    Nv= np.round(fs*T/bwratio).astype('int')+1    

    Nfull= np.floor(bwratio).astype('int')
    eps= bwratio-Nfull

    Np= np.round(fs*T).astype('int')+1
    
    fra_joined= np.array([])
    mod_joined= np.array([0])
    int_joined= np.array([0])
    
    if (Nfull==0):
        fra_joined= np.linspace(0,bwratio,Np)
        mod_joined= np.zeros(Np)
        int_joined= np.zeros(Np)+Int_offset        
    else:
#   Full cycles
        for i in range(Nfull):
            if (np.mod(i,2)==0):
                sig_fra= np.linspace(0,1,Nv)[0:-1]
                sig_mod= np.zeros(Nv)[0:-1]
            else:
                sig_fra= np.linspace(1,0,Nv)[0:-1]
                sig_mod= np.ones(Nv)[0:-1]
            
            sig_int= np.zeros(Nv)[0:-1]+Int_offset+i
            
            fra_joined= np.append(fra_joined,sig_fra)
            mod_joined= np.append(mod_joined,sig_mod)
            int_joined= np.append(int_joined,sig_int)
            print(i,Nfull)
                        
#   Partial cycles
        i= Nfull
        
        Nlen= fra_joined.size
        
        if (np.mod(i,2)==0):
            sig_fra= np.linspace(0,eps,Np-Nlen)
            sig_mod= np.zeros(Np-Nlen)[0:-1]
        else:
            sig_fra= np.linspace(1,1-eps,Np-Nlen)
            sig_mod= np.ones(Np-Nlen)[0:-1]

        sig_int= np.zeros(Np-Nlen)[0:-1]+Int_offset+i
                
        fra_joined= np.append(fra_joined,sig_fra)
        mod_joined= np.append(mod_joined,sig_mod)
        int_joined= np.append(int_joined,sig_int)

    return fra_joined,mod_joined,int_joined,Np,bwratio                          


def process_spectrum(yout,length):                
#    yout_sp= np.fft.fft((yout-np.mean(yout))*2*np.hamming(length))/length    
    yout_sp= np.fft.fft((yout-np.mean(yout))*2*np.hanning(length))/length    
#    yout_sp= np.fft.fft((yout-np.mean(yout)))/length    

    yout_sp_dB= 20*np.log10(np.abs(yout_sp))
    
    yout_sp_f= uniform_filter1d(np.abs(yout_sp)**2,3)    
    yout_sp_f_dB= 10*np.log10(yout_sp_f)

    return yout_sp_dB,yout_sp_f_dB    

def gen_sawt_waveforms(TPER,fs,NREP):
    
    Np= np.round(TPER*fs).astype('int')    
    y= np.linspace(-1,1,Np+1)    
    fsaw=  np.append(np.tile(y[0:-1],NREP),+1)
    
    return fsaw


def gen_ramp_waveforms(TPER,fs,NREP):
    
    Np= np.round((TPER/2)*fs).astype('int')    
    yu= np.linspace(-1,+1,Np+1)
    yd= np.linspace(+1,-1,Np+1)
    y=np.append(yu[0:-1],yd[0:-1])
    
    fsaw=  np.append(np.tile(y,NREP),+1)
    
    return fsaw
