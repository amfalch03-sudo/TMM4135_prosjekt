# -*- coding: utf-8 -*-
"""
Test av 4-noders firkantelement
"""

import numpy as np
import quads_with_TODO as quad

# ----- Topology -------------------------------------------------
# Node 1-4 i (xsi,eta) = (1,1), (-1,1), (-1,-1), (1,-1)
ex = np.array([2.2, 0.0, 0.1, 2.0])
ey = np.array([1.5, 1.2, 0.0, 0.2])

th = 0.1

E  = 2.1e11
nu = 0.3

D = np.array([
        [ 1.0,  nu,  0.],
        [  nu, 1.0,  0.],
        [  0.,  0., (1.0-nu)/2.0]]) * E/(1.0-nu**2)

eq = [1.0, 3.0]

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

for xsi, eta in [(-0.5, 0.3), (0.0, 0.0), (1.0, -1.0)]:
    print('xsi, eta', xsi, eta)

    Be, detJ = quad.quad4_Bmatrix(xsi, eta, ex, ey)

    print('Be @ rigX:\n', Be @ rigX)
    print('Be @ rigY:\n', Be @ rigY)
    print('Be @ rigR:\n', Be @ rigR)

    Ex = Be @ constEx
    Ey = Be @ constEy
    G1  = Be @ constGamma1
    G2  = Be @ constGamma2
    print('Ex:\n',Ex)
    print('Ey:\n',Ey)
    print('G:\n',G1)
    print('G:\n',G2)
