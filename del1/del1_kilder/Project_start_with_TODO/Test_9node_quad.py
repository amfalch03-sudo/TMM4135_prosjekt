# -*- coding: utf-8 -*-
"""
Created on Sun Oct 21 16:38:14 2018

@author: bjohau

Test av 9-noders firkantelement (Q9), bygget på malen i Test_4node_quad.py.
"""

import numpy as np
import quads_with_TODO as quad

# ----- Topology -------------------------------------------------
# A quadrilateral element with 9 nodes (9-node quad), distorted with slightly curved edges.
# Node numbering: corners 1-4 at (xsi,eta) = (1,1), (-1,1), (-1,-1), (1,-1),
# midside nodes 5-8 between 1-2, 2-3, 3-4, 4-1, and centre node 9.
ex = np.array([2.2, 0.0, 0.1, 2.0,  1.1, 0.0, 1.0, 2.15,  1.05])
ey = np.array([1.5, 1.2, 0.0, 0.2,  1.4, 0.6, 0.05, 0.85, 0.7])

th = 0.1
ep = [1,th]

E  = 2.1e11
nu = 0.3

D = np.array([
        [ 1.0,  nu,  0.],
        [  nu, 1.0,  0.],
        [  0.,  0., (1.0-nu)/2.0]]) * E/(1.0-nu**2)

eq = [1.0, 3.0]

Ke = np.zeros((18,18))
fe = np.zeros((18,1))

rigX = np.zeros((18,1))
rigY = np.zeros((18,1))
rigR = np.zeros((18,1))


for i in range(9):
    rigX[i*2  ,0] = 1.0
    rigY[i*2+1,0] = 1.0
    rigR[i*2  ,0] = ey[i]
    rigR[i*2+1,0] = -ex[i]

Ke, fe = quad.quad9_Kmatrix(ex,ey,D,th,eq)

print('Stiffness matrix:\n', Ke)
print('Consistent forces:\n', fe)

fx = Ke @ rigX
fy = Ke @ rigY
fr = Ke @ rigR

print('Force from rigX translation:\n',fx)
print('Force from rigY translation:\n',fy)
print('Force from rigR rotation:\n',fr)


constEx = np.zeros((18,1))
constEy = np.zeros((18,1))
constGamma1 = np.zeros((18,1))
constGamma2 = np.zeros((18,1))


for i in range(9):
    constEx[i*2  ,0] = ex[i]
    constEy[i*2+1,0] = ey[i]
    constGamma1[i*2  ,0] = ey[i]
    constGamma2[i*2+1,0] = ex[i]

numGaussPoints = 3  # Number of integration points
gp, gw = quad.gauss_points(numGaussPoints)  # Get integration points and -weight

area = 0.0
for i in range(numGaussPoints):
    for j in range(numGaussPoints):
        xsi = gp[i]
        eta = gp[j]

        print('xsi', xsi)
        print('eta', eta)

        Be, detJ = quad.quad9_Bmatrix(xsi, eta, ex, ey)
        area += detJ * gw[i] * gw[j]

        print('Be\n', Be)

        print('Be @ rigX:\n', Be @ rigX)  # Should be [0.0, 0.0, 0.0]
        print('Be @ rigY:\n', Be @ rigY)  # Should be [0.0, 0.0, 0.0]
        print('Be @ rigR:\n', Be @ rigR)  # Should be [0.0, 0.0, 0.0]

        Ex = Be @ constEx
        Ey = Be @ constEy
        G1  = Be @ constGamma1
        G2  = Be @ constGamma2
        print('Ex:\n',Ex)  # Should be [1.0, 0.0, 0.0]
        print('Ey:\n',Ey)  # Should be [0.0, 1.0, 0.0]
        print('G1:\n',G1)  # Should be [0.0, 0.0, 1.0]
        print('G2:\n',G2)  # Should be [0.0, 0.0, 1.0]

# Sum of consistent forces should equal the total body force eq * th * area
print('Sum fe x:', fe[0::2].sum(), ' expected:', eq[0]*th*area)
print('Sum fe y:', fe[1::2].sum(), ' expected:', eq[1]*th*area)
