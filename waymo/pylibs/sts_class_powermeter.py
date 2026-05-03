# -*- coding: utf-8 -*-
"""
Created on Mon Feb  4 15:18:47 2019

@author: Apu
"""
#import visa
import pyvisa as visa

class powermeter:

    def __init__(self,ipno):

        self.VISA_ADDRESS = 'TCPIP::'+ipno+'::5025::SOCKET'
        
        try:
            # Create a connection (instr) to the TCP/IP socket on the instrument.
            self.resourceManager = visa.ResourceManager()
            self.instr = self.resourceManager.open_resource(self.VISA_ADDRESS)
        
            # For Serial and TCP/IP socket connections enable the read Termination Character, or read's will timeout
            if self.instr.resource_name.startswith('ASRL') or self.instr.resource_name.endswith('SOCKET'):
                self.instr.read_termination = '\n'
        
            # We can find out details of the connection
        #    print('IP: %s\nHostname: %s\nPort: %d\n' %
        #          (self.instr.get_visa_attribute(visa.constants.VI_ATTR_TCPIP_ADDR),
        #           self.instr.get_visa_attribute(visa.constants.VI_ATTR_TCPIP_HOSTNAME),
        #           self.instr.get_visa_attribute(visa.constants.VI_ATTR_TCPIP_PORT)))
        
            # Send the *IDN? and read the response
            self.instr.write('*IDN?')
            self.idn = self.instr.read()
        
        except visa.Error as ex:
            print('An error occurred: %s' % ex)
    
            
        return


    def close_instr(self):

        self.instr.close()
        self.resourceManager.close()        
        
        return


    def read_instr(self):
        
        self.instr.write('ABORt')
        self.instr.write('FETCh?')
        pwr= self.instr.read()
        
        return pwr

            