# -*- coding: utf-8 -*-
"""
Created on Sun Oct 21 16:38:14 2018

@author: bjohau
"""

import numpy as np
import quads_with_TODO as quad

# ----- Topology -------------------------------------------------
# A quadrilateral element with 4 nodes (4-node quad), slightly distorted
ex = np.array([0.05,1.0,1.2,0.1])
ey = np.array([0.05,0.2,1.0,0.1])

th = 0.1
ep = [1,th]

E  = 2.1e11
nu = 0.3

D = np.array([
        [ 1.0,  nu,  0.],
        [  nu, 1.0,  0.],
        [  0.,  0., (1.0-nu)/2.0]]) * E/(1.0-nu**2)

eq = [1.0, 3.0]

Ke = np.zeros((8,8))
fe = np.zeros((8,1))

rigX = np.zeros((8,1))
rigY = np.zeros((8,1))
rigR = np.zeros((8,1))


for i in range(4):
    rigX[i*2  ,0] = 1.0
    rigY[i*2+1,0] = 1.0
    rigR[i*2  ,0] = ey[i]
    rigR[i*2+1,0] = -ex[i]

Ke, fe = quad.quad4_Kmatrix(ex,ey,D,th,eq)

print('Stiffness matrix:\n', Ke)
print('Consistent forces:\n', fe)

fx = Ke @ rigX
fy = Ke @ rigY
fr = Ke @ rigR

print('Force from rigX translation:\n',fx)
print('Force from rigY translation:\n',fy)
print('Force from rigR rotation:\n',fr)


constEx = np.zeros((8,1))
constEy = np.zeros((8,1))
constGamma1 = np.zeros((8,1))
constGamma2 = np.zeros((8,1))


for i in range(4):
    constEx[i*2  ,0] = ex[i]
    constEy[i*2+1,0] = ey[i]
    constGamma1[i*2  ,0] = ey[i]
    constGamma2[i*2+1,0] = ex[i]

numGaussPoints = 2  # Number of integration points
gp, gw = quad.gauss_points(numGaussPoints)  # Get integration points and -weight

for i in range(numGaussPoints):
    for j in range(numGaussPoints):
        xsi = gp[i]
        eta = gp[j]

        print('xsi', xsi)
        print('eta', eta)

        Be, detJ = quad.quad4_Bmatrix(xsi, eta, ex, ey)

        print('Be\n', Be)

        Ex = Be @ constEx
        Ey = Be @ constEy
        G1  = Be @ constGamma1
        G2  = Be @ constGamma2
        print('Ex:\n',Ex)  # Should be [1.0, 0.0, 0.0]
        print('Ey:\n',Ey)  # Should be [0.0, 1.0, 0.0]
        print('G1:\n',G1)  # Should be [0.0, 0.0, 1.0]
        print('G2:\n',G2)  # Should be [0.0, 0.0, 1.0]
