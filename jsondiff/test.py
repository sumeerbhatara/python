# -*- coding: utf-8 -*-
"""
Created on Thu Nov 28 11:26:37 2019

@author: Steradian
"""

import json
from jsondiff import diff

cfgFile1 = 'sys_config1.json'
with open(cfgFile1, "r") as read_file:
    config = {}
    config1 = json.load(read_file)

cfgFile2 = 'sys_config2.json'
with open(cfgFile2, "r") as read_file:
    config = {}
    config2 = json.load(read_file)

configDiff = diff(config1, config2)

for key, value in configDiff.items():
    print("key: {}, value = {}".format(key, value))


    