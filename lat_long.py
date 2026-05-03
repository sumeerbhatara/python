# -*- coding: utf-8 -*-
"""
Created on Wed Jun 15 23:23:46 2022

@author: sumeerb
"""

import numpy as np

radius = 6378137

def latlngToGlobalXY(lat, lng):
    #Calculates x based on cos of average of the latitudes
    lat = lat*np.pi/180
    lng = lng * np.pi/180
    x = radius*lng*np.cos(lat)
    #Calculates y based on latitude
    y = radius*lat
    return x, y

# poly = np.array([12.992308880388512,77.70285219002304,
#                  12.992293288147888,77.70293365898566,
#                  12.992182970332447,77.70291205922408,
#                  12.992197789219421,77.70283045031456])

poly = np.array([12.99242313241735,77.70288193747962,
                 12.992189556479678,77.70283966969247,
                 12.99217843745945,77.70290438547023,
                 12.99241318686753,77.70294754650283])

#radCord = np.array([12.992045170075214, 77.70284620524497])
radCord = np.array([12.992087364461351, 77.70285522191868])

rotAng = 10

poly_x = poly[0::2]
poly_y = poly[1::2]

polyVertices = poly_x + 1j * poly_y
radVertex = radCord[0] + 1j*radCord[1]

x0, y0 = latlngToGlobalXY(poly_x[0], poly_y[0])
x1, y1 = latlngToGlobalXY(poly_x[1], poly_y[1])

x2, y2 = latlngToGlobalXY(poly_x[2], poly_y[2])

x3, y3 = latlngToGlobalXY(poly_x[3], poly_y[3])

x_rad, y_rad = latlngToGlobalXY(radCord[0], radCord[1])

v0 = x0 + 1j*y0
v1 = x1 + 1j*y1
v2 = x2 + 1j*y2
v3 = x3 + 1j*y3

v_rad = x_rad + 1j*y_rad

v0_= np.exp(-1j*rotAng * np.pi/180) * v0

v1_= np.exp(-1j*rotAng * np.pi/180) * v1

v2_= np.exp(-1j*rotAng * np.pi/180) * v2

v3_= np.exp(-1j*rotAng * np.pi/180) * v3

v_rad_= np.exp(-1j*rotAng * np.pi/180) * v_rad

vertices = np.vstack((v0_, v1_, v2_, v3_))

print(vertices - v_rad_)