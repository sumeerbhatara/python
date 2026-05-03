# -*- coding: utf-8 -*-
"""
Created on Tue Jul 21 17:19:25 2020

@author: Steradian
"""

import paramiko
port =22
ssh = paramiko.SSHClient()
ssh.set_missing_host_key_policy(paramiko.AutoAddPolicy())
ssh.connect("192.168.1.81",port,"root", "123")
stdin, stdout, stderr = ssh.exec_command("****************************")
print(stdout.readlines())
ssh.close()