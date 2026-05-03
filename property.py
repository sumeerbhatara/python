# -*- coding: utf-8 -*-
"""
Created on Thu Nov 28 11:56:04 2019

@author: Steradian
"""

class Person():
    
    def __init__(self, firstname, lastname):
        self.first = firstname
        self.last = lastname
        
    @property    
    def fullname(self):
        return self.first + ' '+ self.last
    
    @fullname.setter
    def fullname(self, name):
        firstname, lastname = name.split()
        self.first = firstname
        self.last = lastname
        
    @fullname.deleter
    def fullname(self):
        self.first = None
        self.last = None        
    
    @property
    def email(self):
        return '{}.{}@email.com'.format(self.first, self.last)
    
