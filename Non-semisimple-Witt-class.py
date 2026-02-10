#!/usr/bin/env python
# coding: utf-8

# In[1]:


import matplotlib.pyplot as plt
import numpy as np
import math
from sympy import Poly, sqrt, exp, pi, I, symbols, re, div, S, simplify, latex, Eq, solve, Matrix, sin, lambdify,nsolve, eye, Integer, factorint, expand_complex, cyclotomic_poly, resultant
import copy
from IPython.display import display, Math



# In[5]:


# Positive roots
proots_float = [
    (math.sqrt(3), -3),
    (math.sqrt(3), -1),
    (2*math.sqrt(3), 0),
    (math.sqrt(3),1),
    (math.sqrt(3),3),
    (0, 2)
]

# Positive roots symbolic
proots = [
    (sqrt(3), -3),
    (sqrt(3), -1),
    (2*sqrt(3), 0),
    (sqrt(3),1),
    (sqrt(3),3),
    (0, 2)
]

# Root decomposition of positive roots
proots_asroots = [
    (1, 0),
    (1, 1),
    (2, 3),
    (1, 2),
    (1, 3),
    (0, 1)
]

# Weight decomposition of positive roots
proots_asweights = [
    (2, -3),
    (1, -1),
    (1, 0),
    (0, 1),
    (-1, 3),
    (-1, 2)
]

# Negative roots as numbers
nroots_float = [(-x,-y) for (x,y) in proots_float]
# Negative roots symbolic
nroots = [(-x,-y) for (x,y) in proots]

# Roots as symbols
roots = proots + nroots
# Roots as numbers
roots_float = proots_float + nroots_float
# Dual roots (symb)
roots_dual = [((2*x/(x**2+y**2)), (2*y/(x**2+y**2))) for (x,y) in roots]

#Dot product
def dot(u,v):
 return u[0]*v[0]+u[1]*v[1]

#Fundamental weights
w1 = proots[2]
w2 = proots[3]

#Returns the relative position with respect to reflection planes for all positive roots in proots: position i is +1 if in the same half-plane as proot[i], -1 otherwise 
def WeylChamber(x,y):
    ww1 = [x*k for k in w1]
    ww2 = [y*k for k in w2]
    x1 = ww1[0] + ww2[0]
    x2 = ww1[1] + ww2[1]
    sign = []
    tt = [dot((x1,x2), u) for u in proots]
    for i in range(0,6):
        if tt[i]>=0:
            sign.append(1)
        else:
            sign.append(-1)
    return sign

#Reflection of weight (x,y) with respect to positive root proot[i]
def reflect(x,y,i):
    ref1 = x - dot((x*w1[0]+y*w2[0], x*w1[1]+y*w2[1]), roots_dual[i])*(proots_asweights[i][0])
    ref2 = y - dot((x*w1[0]+y*w2[0], x*w1[1]+y*w2[1]), roots_dual[i])*(proots_asweights[i][1]) 
    return (int(ref1), int(ref2))
#Gives coordinates of weight v as a vector on 2d plane
def weight_to_eucl(v):
    x1 = v[0]*w1[0]+v[1]*w2[0]
    x2 = v[0]*w1[1]+v[1]*w2[1]
    return (x1,x2)
#Gives numeric value of a vector with symbolic coordinates
def numeric(v):
    return (float(v[0]), float(v[1]))

#Returns the unique dominant weight in the finite Weyl orbit of weight (x,y)
def dom_rep(x,y):
    wc = WeylChamber(x,y)
    A = []
    a = x
    b = y
    for i in range(0,6):
        if wc[i] == -1:
            A.append(i)
    if len(A) == 0:
        return (x,y)
    elif A[0] == 0:
        for i in reversed(A):
            v = reflect(a, b, i)
            i == i+1
            a = v[0]
            b = v[1]
        return (int(a),int(b))
    else:
        a = x
        b = y
        for i in A:
            v = reflect(a, b, i)
            i == i+1
            a = v[0]
            b = v[1]
        return (int(a),int(b))

#Returns all weights in the finite Weyl orbit of weight (x,y) as a set
def WeylOrbit(x,y):
    v = dom_rep(x,y)
    A = []
    u = v
    for i in range (0,6):
        u = reflect(u[0], u[1], i)
        A.append(u)
    for i in range (0,6):
        u = reflect(u[0], u[1], i)
        A.append(u)
    A_unique = []
    for x in A:
        if x not in A_unique:
            A_unique.append(x)
    return (A_unique)
    
#Applies all Weyl group elements to weight (x,y)
def WeylAction(x,y):
    v = dom_rep(x,y)
    A = []
    u = v
    for i in range (0,6):
        u = reflect(u[0], u[1], i)
        A.append(u)
    for i in range (0,6):
        u = reflect(u[0], u[1], i)
        A.append(u)
    
    return (A)

def is_linked(w,u): #Checks if two weights are in the same W_aff-orbit
    WOrho = WeylOrbit(w[0]+1, w[1]+1)
    WO_dot = [(v[0]-1, v[1]-1) for v in WOrho] #W-orbit of w under the dot-action
    k = False
    for v in WO_dot:
        if abs(v[0]-u[0]) % p == 0 and abs(v[1] - u[1]) % p == 0:
            k = True
    return k

t = symbols('t')
s = symbols('s')
#Returns Weyl numerator and Weyl denominator as polynomials in t (w1) and s (w2)
def WeylChar(x,y):
    num = t+s
    den = t+s
    A = WeylAction(x+1,y+1)
    C = WeylAction(1,1)
    #B = [[0 for j in range(-100, 100)] for i in range(-100,100)]
    for i in range(0, len(A)):
        num = num +((-1)**(i+1))*(t**(A[i][0]+200))*(s**(A[i][1]+200))
        den = den + ((-1)**(i+1))*(t**(C[i][0]+100))*(s**(C[i][1]+100))

    num = num - t - s
    den = den - t - s
            
    return (num, den)

#Returns list character(a,b) whose (i,j) entry is the multiplicity of weight (i-50, j-50) in V(a,b)
def character(a,b):
    q = simplify(WeylChar(a,b)[0])
    p = simplify(WeylChar(a,b)[1])
    ch1 = div(q, p, domain='QQ')[0]
    ch = ch1.expand()
    l=[]
    for i in range(100):
        row=[]
        for j in range(100):
            row.append(ch.coeff(t,50+i).coeff(s,50+j))
        l.append(row)
    return(l)
#Command to print all weights in a list with nonzero multiplicities, where (i,j) entry of list is interpreted as multiplicity of weight (i-50,j-50)    
def print_char(l):
    for i in range(100):
        for j in range(100):
            if l[i][j] != 0:
                print(f"{l[i][j]}*({i-50},{j-50})")


#Returns the sign of element w in the Weyl group that sends weight (x,y) -> w(x,y) to the dominant chamber
def chamber_sign(a,b):
    w = WeylChamber(a,b)
    s = 1
    for i in range(len(w)):
        s = s*w[i]
    return s
#Returns the list with (i,j) entry equal to the multiplicity of V(i-50,j-50) in (the Weyl filtration of) the tensor product of V(a,b) and V(x,y)
def WeylTens(a,b,x,y):
    ch = character(a,b)
    l=[[0 for j in range(100)] for i in range(100)]
    for i in range(100):
        for j in range(100):
            if ch[i][j] != 0:
                if i+x-50 != -1 and j+y-50 !=-1:
                    i1 = dom_rep(i+x-50+1, j+y-50+1)[0]+50-1
                    j1 = dom_rep(i+x-50+1, j+y-50+1)[1]+50-1
                    l[i1][j1] += chamber_sign(i+x-50+1, j+y-50+1)*ch[i][j]
                    #if i1>65 or j1>65:
                     #   print(f'We tensored V({a},{b}) and V({x},{y}) and got weight ({i1-50},{j1-50})')
    return l



# In[21]:


#Alcoves and orbits

p = 7

#List of all dominant weights in the second cell
proj = [
    (0,1), (0,2), (0,3), (0,4), (0,5), (0,6), (0,7), (0,8), (0,9),
    (1,0), (1,1), (1,2), (1,3), (1,4), (1,5), (1,6), 
    (2,0), (2,1), (2,2), (2,3), (3,0), (3,1), (4,0)    
]
proj.sort(key=lambda p: ((2*(p[0]) + p[1]), p[1]), reverse=False)

surviving = [(0,0)]+proj
boundary = [(3,2),(2,4),(4,1),(1,7),(5,0),(0,10)]
closure = surviving+boundary
closure.sort(key=lambda p: ((2*(p[0]) + p[1]), p[1]), reverse=False)

#closure is a list of weights in the closure of the first two cells

#Alc[i] is a list of weights in A_i (alcove numer i) for the 9 alcoves in the first two cells.
Alc = [[(0,0), (0,1)], [(0,2), (0,1), (1,0), (0,3)], [(1,1), (1,0), (0,3), (0,4), (1,2), (2,0)], [(2,1), (0,4), (1,2), (2,0), (3,0),(1,3)], 
        [(2,2), (3,0), (1,3), (0,5), (1,4), (2,3), (3,1)], [(1,5), (0,5), (1,4), (2,3), (2,4), (0,6), (1,6)],
       [(0,7), (0,6), (1,6), (0,8)], [(4,0), (3,1), (3,2), (4,1), (5,0)], [(0,9), (0,8), (1,7), (0,10)]]

#Weights in the interrior the first 9 alcoves:
Alc_int = [[(0, 0)], [(0, 2)], [(1, 1)], [(2, 1)], [(2, 2)], [(1, 5)], [(0, 7)], [(4, 0)], [(0, 9)]]



Orbits = [] #List of all W_aff orbits


for w in Alc[4]:
    r=[]
    for i in range(9):
        r.append([])
    Orbits.append(r)

for j,w in enumerate(Alc[4]):
    for i in range(9):
        for v in Alc[i]:
            if is_linked(w, v):
                Orbits[j][i].append(v)

def W_affOrbit(w): #Returns the list with 9 entries, W_affOrbit(w)[i] consists of weights in A_i that are in the orbit of w under the action of W_aff

    i=0
    Or = copy.deepcopy(Orbits)
    for j,u in enumerate(Alc[4]):
        if is_linked(w,u):
            i = j
        
    
    return Or[i]

def alcoves(w):  #Returns the list of alcoves whose closure contains w
    al = []
    for i in range(9):
        if w in Alc[i]:
            al.append(i)
    return al

def W_affOrb_reduced(w):   #Returns the W_aff-orbit of w without repetitions
    O = copy.deepcopy(W_affOrbit(w))
    O_red = []
    for i in range(9):
        O_red.append([])
        
    for i,l in enumerate(O):
        if len(l)>0 and l not in O_red:
            O_red[i] = l

    return O_red



# In[10]:


#KL polynomials

 #List with (i,j) entry = standard filtration of T(i,j)
tilt_decomp = [[[(0,0)], [(0,1)], [(0,2), (0,0)], [(0,3)], [(0,4)], [(0,5)], 
        [(0,6)], [(0,7),(1,5)],  [(0,8), (2,4)],  [(0,9), (0,7), (1,5), (3,3)], [(0,10), (0,6), (4,2)]],
    [[(1,0)], [(1,1), (0,2)], [(1,2)], [(1,3)],  [(1,4)], [(1,5), (2,2)], [(1,6)], [(1,7), (1,6), (2,5)], [], [], []],
    [[(2,0)], [(2,1), (1,1)], [(2,2),(2,1)], [(2,3)], [(2,4), (3,1)],[],[],[],[],[],[]],
    [[(3,0)], [(3,1)], [(3,2), (2,3)],[],[],[],[],[],[],[],[]], 
    [[(4,0), (2,2)],[],[],[],[],[],[],[],[],[],[]],
    [[(5,0),(0,5)],[],[],[],[],[],[],[],[],[],[]]]


for i in range(6):
    for j in range(89):
        tilt_decomp[i].append([])

for i in range(6,100):
    row=[]
    for j in range(100):
        row.append([])
    tilt_decomp.append(row)  

tilt_decomp[0][11]=[(0,11), (5,1), (5,0), (0,5)]
tilt_decomp[0][12]=[(0,12),(6,0),(5,1),(0,4)]
tilt_decomp[1][8]=[(1,8), (0,9), (3,4), (3,3), (1,5), (0,7)]
tilt_decomp[1][9]=[(1,9), (4,3), (1,4), (4,1)]
tilt_decomp[1][10]=[(1,10), (5,2), (4,2), (1,3)]
tilt_decomp[1][11]=[(1,11),(6,1),(4,3),(1,2)]
tilt_decomp[1][12]=[(1,12),(2,9),(5,3),(7,0),(4,4),(3,4),(1,1),(2,1)]
tilt_decomp[2][6]=[(2,6), (2,4), (0,8)]
tilt_decomp[3][3]=[(3,3),(1,5),(2,2),(4,0)]
tilt_decomp[3][4]=[(3,4),(3,3),(1,5),(0,7),(2,2),(2,1)]
tilt_decomp[2][5]=[(2,5),(1,6),(3,0)]
tilt_decomp[4][1]=[(4,1),(1,4)]
tilt_decomp[4][2]=[(4,2),(0,6),(1,3)]
tilt_decomp[4][4]=[(4,4),(3,4),(1,1),(2,1),(2,2),(1,5)]
tilt_decomp[3][5]=[(3,5),(2,3),(2,0)]
tilt_decomp[4][3]=[(4,3),(1,2),(1,4)]
tilt_decomp[5][1]=[(5,1),(0,4),(0,5)]
tilt_decomp[2][8]=[(2,8),(1,8),(4,4),(3,4),(3,3),(1,5),(2,2),(4,0)]
tilt_decomp[2][7]=[(2,7), (3,5), (2,3), (3,2)]
tilt_decomp[3][6] = [(3,6), (2,6), (2,4), (3,1)]
tilt_decomp[2][9]=[(2,9), (2,8),(5,3), (4,4), (3,4), (3,3),(2,2), (2,1)]
tilt_decomp[3][7] = [(3,7), (4,5), (2,5), (3,0)]
tilt_decomp[2][10]=[(2,10),(6,2),(3,5),(2,0)]
tilt_decomp[4][7]=[(4,7),(2,9),(2,8),(4,4),(5,3),(5,5)]
tilt_decomp[3][8]=[(3,8),(3,6),(5,4)]
tilt_decomp[4][6]=[(4,6),(3,7),(4,5)]
tilt_decomp[5][6]=[(5,6),(5,2),(1,10)]
tilt_decomp[3][10]=[(3,10),(1,12),(4,7),(2,9),(2,8),(4,4),(5,3),(5,5),(7,2),(7,0),(1,8),(3,4)]
tilt_decomp[2][11]=[(2,11),(3,8),(3,6),(5,4),(7,1),(2,6)]
tilt_decomp[3][9]=[(3,9),(2,10),(6,3),(6,2),(3,5),(2,7)]
tilt_decomp[4][8]=[(4,8),(1,11),(6,4),(6,1),(4,3),(1,9)]
tilt_decomp[5][7]=[(5,7),(0,12),(6,5),(6,0),(5,1),(0,11)]
tilt_decomp[7][0]=[(7,0),(5,3),(1,1),(2,1)]
tilt_decomp[6][0]=[(6,0),(0,4)]
tilt_decomp[6][1]=[(6,1),(1,2)]
tilt_decomp[6][2]=[(6,2),(2,0)]
tilt_decomp[5][3]=[(5,3),(4,4),(0,2),(1,1),(2,1),(2,2)]
tilt_decomp[4][5]=[(4,5),(1,0),(3,0)]
tilt_decomp[5][2]=[(5,2),(0,3),(1,3)]
tilt_decomp[5][5]=[(5,5),(5,3),(4,4),(2,8),(0,0),(0,2),(2,2),(4,0)]
tilt_decomp[5][4]=[(5,4),(3,6),(0,1),(3,1)]
tilt_decomp[0][14]=[(0,14),(1,12),(0,2),(1,1),(4,4),(5,3)]
tilt_decomp[0][13]=[(0,13),(0,3),(5,2)]
tilt_decomp[1][13]=[(1,13),(1,0),(4,5)]
tilt_decomp[7][2]=[(7,2),(7,0),(5,5),(5,3)]
tilt_decomp[6][3]=[(6,3),(6,2)]
tilt_decomp[6][4]=[(6,4),(6,1)]
tilt_decomp[6][5]=[(6,5),(6,0)]
tilt_decomp[7][1]=[(7,1),(5,4)]
tilt_decomp[0][15]=[(0,15), (2,11), (3,6),(5,4), (0,1)]
tilt_decomp[0][16]=[(0,16), (0,14),(1,12),(3,10),(2,8),(4,4),(5,3),(5,5),(0,0),(0,2)]
tilt_decomp[0][15]=[(0,15),(2,11),(3,6),(5,4),(0,1)]
tilt_decomp[1][15]=[(1,15),(0,16),(3,11),(3,10),(1,12),(0,14),(4,7),(2,9),(2,8),(4,4),(5,3),(5,5)]
tilt_decomp[1][14]=[(1,14),(1,13),(2,12),(4,6),(3,7),(4,5)]
tilt_decomp[0][17]=[(0,17),(4,9),(0,13),(1,10),(5,2),(5,6)]
tilt_decomp[2][13]=[(2,13), (0,15), (2,11),(3,8),(5,4),(3,6)]
tilt_decomp[3][11]=[(3,11),(3,10),(1,12),(0,14),(2,9),(2,8),(1,8),(4,7),(5,5),(7,2),(8,1),(0,9),(3,3),(3,4),(4,4),(5,3)]
tilt_decomp[2][12]=[(2,12),(1,13),(3,7),(1,7),(4,6),(8,0),(4,5),(2,5)]
tilt_decomp[4][9]=[(4,9),(0,13),(1,10),(0,10),(4,2),(5,2),(5,6),(7,3)]
tilt_decomp[2][15]=[(2,15),(1,15),(3,11),(4,11),
                    (3,10),(3,10),(1,12),(1,12),(2,9),(2,9),(4,7),(4,7),(5,5),(7,2),
                    (5,3),(7,0),(4,4),(2,8),(1,8),(3,4)]
tilt_decomp[2][14]=[(2,14),(3,12),(3,9),(3,9),(2,10),(2,10),(6,3),(6,2),(2,7),(3,5)]
tilt_decomp[0][18]=[(0,18),(5,8),(5,7),(5,7),(0,12),(0,12),(6,5),(6,0),(5,1),(0,11)]
tilt_decomp[1][16]=[(1,16),(4,10),(4,8),(4,8),(1,11),(1,11),(6,4),(6,1),(4,3),(1,9)]
tilt_decomp[3][13]=[(3,13),(2,13),(2,11),(2,11),(3,8),(3,8),(5,4),(7,1),(3,6),(2,6)]
tilt_decomp[7][7] = [(7,7), (5,10), (4,11), (3,11), (3,10), (4,7), (5,5), (7,2), (8,1), (9,1), (9,2), (8,5)]
tilt_decomp[6][6]=[(6,6)]
tilt_decomp[7][6]=[(7,6), (5,9), (4,9), (5,6), (7,3), (8,3)]
tilt_decomp[6][7]=[(6,7),(5,8),(5,7),(6,5),(7,4),(7,5)]
tilt_decomp[6][8]=[(6,8),(4,10),(4,8),(6,4),(8,2),(8,4)]
tilt_decomp[6][9]=[(6,9),(3,12),(3,9),(6,3),(9,0),(9,3)]
tilt_decomp[8][6]=[(8,6),(10,0),(8,0),(4,6),(2,12),(4,12)]
tilt_decomp[8][1] = [(8,1), (4,4), (5,3), (5,5), (4,7), (7,2)]
tilt_decomp[7][3]= [(7,3), (5,6), (5,2)]
tilt_decomp[8][0]=[(8,0), (4,6), (4,5)]
tilt_decomp[9][1]=[(9,1), (3,4), (4,4), (8,1), (7,2), (5,5), (4,7), (3,10)]
tilt_decomp[8][2]=[(8,2), (6,4), (4,8), (4,3)]
tilt_decomp[9][0]=[(9,0),(6,3), (3,9), (3,5) ]
tilt_decomp[7][4]=[(7,4),(6,5), (5,7),(5,1)]
tilt_decomp[4][11]=[(4,11), (3,11), (3,10), (4,7), (5,5), (7,2), (8,1), (9,1), (1,12), (2,9), (2,8), (1,8), (4,0),(3,3), (3,4), (4,4)]
tilt_decomp[4][10]=[(4,10), (4,8), (6,4), (8,2), (1,11), (1,9), (4,1), (4,3)]
tilt_decomp[5][8]=[(5,8), (5,7), (6,5), (7,4), (0,12), (0,11), (5,0), (5,1)]
tilt_decomp[3][12]=[(3,12), (3,9), (6,3), (9,0), (2,10), (2,7), (3,2), (3,5)]
tilt_decomp[5][10]=[(5,10), (3,3), (3,4), (2,9), (2,8), (4,11), (3,11), (3,10), (4,7), (5,5), (7,2), (8,1), (9,1), (9,2)]
tilt_decomp[5][9]=[(5,9), (4,9), (5,6), (7,3), (8,3), (4,2), (1,10)]
tilt_decomp[4][12]=[(4,12), (2,12), (4,6), (8,0), (10,0), (2,5), (3,7)]
tilt_decomp[9][2]=[(9,2), (3,3), (3,4), (9,1), (8,1), (7,2), (5,5), (4,7), (3,10), (3,11)]
tilt_decomp[8][3]=[(8,3), (7,3), (5,6), (4,9), (4,2)]
tilt_decomp[10][0]=[(10,0), (2,5), (8,0), (4,6), (2,12)]
tilt_decomp[8][5]=[(8,5), (4,0), (3,3), (9,2), (9,1), (8,1), (7,2), (5,5), (4,7), (3,10), (3,11), (4,1)]
tilt_decomp[7][5]=[(7,5), (7,4), (6,5), (5,7), (5,8), (5,0)]
tilt_decomp[8][4]=[(8,4), (4,1), (8,2), (6,4), (4,8), (4,10)]
tilt_decomp[9][3]=[(9,3), (3,2), (9,0), (6,3), (3,9), (3,12)]
tilt_decomp[2][16]=[(2,16), (2,15), (4,11), (5,10),(3,11), (3,11), (3,10), (3,10),
                    (4,7), (4,7), (5,5), (5,5), (7,2), (8,1), 
                    (5,3), (4,4), (3,4), (3,3),
                    (0,9), (1,8), (2,8), (2,8), (2,9), (2,9), (1,12), (0,14)]
tilt_decomp[1][17]=[(1,17), (5,9), (4,9), (4,9), (5,6), (5,6), (7,3), 
                    (5,2), (4,2), (0,10), (1,10), (1,10), (0,13)]
tilt_decomp[3][14]=[(3,14), (4,12), (2,12), (2,12), (4,6),(4,6), (8,0), 
                    (4,5), (2,5), (1,7), (3,7), (3,7), (1,13)]


# In[11]:


#Take a list of multiplicities of Weyl modules in some standard filtration of a tilting module T. 
#Return the list of multiplicities of indecomposable tiltings in T.
#Entry (i,j) = multiplicity of T(i-50,j-50)
def Tilt_decompose(l):
    m = copy.deepcopy(l)
    c = 0
    d = []
    for i in range(100):
        row=[]
        for j in range(100):
            row.append(0)
        d.append(row)
    pairs = []
    for i in range(50, 100):
        for j in range(50, 100):
            pairs.append((i, j))
    
    # Sort by descending (2*i+j) and then by descending j
    pairs.sort(key=lambda p: (2*(p[0]-50) + (p[1]-50), p[1]-50), reverse=True)
    for (i,j) in pairs:
        if m[i][j] != 0:        
            d[i][j] += m[i][j]
            k = m[i][j]
            for v in tilt_decomp[i-50][j-50]:
                m[v[0]+50][v[1]+50] -= k
                if m[v[0]+50][v[1]+50]<0:
                    print(f'decomposing ({i-50},{j-50}) got {v}')
    for (i,j) in pairs:
        if l[i][j] != 0 and len(tilt_decomp[i-50][j-50])==0:
             print(f'Add KL polynomial for ({i-50},{j-50}) in tilt decompose')
            
   
    return d

#Adds two characters
#Take two lists with multiplicities
#Return list with sums of multiplicities
def add_char(l,m):
    d = copy.deepcopy(l)
    if not isinstance(d, str):
        for i in range(100):
            for j in range(100):
                d[i][j] += m[i][j]
    return d

#Returns a list of multiplicities of V(i-50,j-50) in the tensor product of T(a,b) and T(x,y)
def TensTilt(a,b,x,y):
    d = []
    l=[]
    m=[]
    for i in range(100):
        row=[]
        for j in range(100):
            row.append(0)
        d.append(row)
    if len(tilt_decomp[a][b])==0:
        print(f'Add KL poly for ({a},{b}) in tenstilt')
    if len(tilt_decomp[x][y])==0:
        print(f'Add KL poly for ({x},{y}) in tenstilt')
    for v in tilt_decomp[a][b]:
        for w in tilt_decomp[x][y]:
            l = WeylTens(v[0],v[1],w[0],w[1])
            m = add_char(l,d)
            d = m
    return(d)

#Subtract characters
def minus_char(l,m):
    d = copy.deepcopy(l)
    for i in range(100):
        for j in range(100):
            d[i][j] -= m[i][j]
    return d
#Returns the list of multiplicities of V(i-50,j-50) in T(a,b)
def Tilt_char(a,b):
    d = []
    for i in range(100):
        row=[]
        for j in range(100):
            row.append(0)
        d.append(row)
    for v in tilt_decomp[a][b]:
        d[v[0]+50][v[1]+50]+=1
    return d
#Returns the list of multiplicities of T(a,b) in T(a,b) (1 in position (a,b), zeroes everywhere else)
def Tilt(a,b):
    d = []
    for i in range(100):
        row=[]
        for j in range(100):
            row.append(0)
        d.append(row)
    d[a+50][b+50] = 1
    return(d)

#Takes characters of two tilting modules in terms of indecomposable modules T(a,b)
#Returns character of the tensor product in terms of T(a,b)
#Entry (i,j) is the multiplicity of T(i-50, j-50)
def tensor(l,m):
    d = []
    g=[]
    f=[]
    for i in range(100):
        row=[]
        for j in range(100):
            row.append(0)
        d.append(row)
    for i in range(50,100):
        for j in range(50,100):
            if l[i][j] != 0:
                for a in range(50,100):
                    for b in range(50,100):
                        if m[a][b] != 0:
                            g = TensTilt(i-50,j-50, a-50, b-50)
                            f = add_char(Tilt_decompose(g), d)
                            d = f
    return d
            

#Delete all tiltings that are not in proj
def quot(l):
    m=copy.deepcopy(l)
    for i in range(50,100):
        for j in range(50,100):
            if (i-50, j-50) not in proj and l[i][j] != 0:
                m[i][j] = 0
    return m

def tens_quot(l,m): #Tensor product in the quotient category
    return quot(tensor(quot(l),quot(m)))


# In[12]:


#If closure[i] is weight w then b10[i] is the character (w.r.t. indecomposable tiltings) of T(1,0)\otimes T(w)
#Similarly b01[i] is the char of T(0,1)\otimes T(w)
#That is, b10[i][k+50][l+50] is the multiplicity of T(k,l) in T(1,0)\otimes T(w).
x = Tilt(1,0)
y = Tilt(0,1)
b10 = []
b01 = []
for v in closure:
    b10.append(tensor(x, Tilt(v[0],v[1])))
    b01.append(tensor(y, Tilt(v[0],v[1])))


# In[14]:


Mat10 = [] #Matrix whose i'th column is the decomposition of T(1,0)\otimes T(w) (where closure[i]=w)
#Mat10[k][i] is the multiplicity of T(v) in T(1,0)\otimes T(w), where closure[i]=w, closure[k]=v
#Mat10 is the matrix of multiplication by T(1,0)
Mat01= [] #Matrix whose i'th column is the decomposition of T(0,1)\otimes T(w) (where closure[i]=w)
for i in range(len(closure)):
    r = []
    for j in range(len(closure)):
        r.append(0)
    Mat10.append(r)

for i in range(len(closure)):
    r = []
    for j in range(len(closure)):
        r.append(0)
    Mat01.append(r)


for j in range(len(closure)):
    for i,v in enumerate(closure):
        Mat10[i][j] = b10[j][v[0]+50][v[1]+50]

for j in range(len(closure)):
    for i,v in enumerate(closure):
        Mat01[i][j] = b01[j][v[0]+50][v[1]+50]


# In[15]:


MX = Matrix(Mat10)
MY = Matrix(Mat01)

pow_mat=[]  #pow_mat[i] is the matrix of multiplication by T(1,0)^{\otimes w_0}\otimes T(0,1)^{\otimes w_1}, where (w_0,w_1)=closure[i]
for v in closure:
    pow_mat.append(MX**(v[0])*MY**(v[1]))

power=[] #power[i] = pow_mat[i]*one 
#meaning that power[i][k][0] is the multiplicity of T(v) in T(1,0)^{\otimes w_0}\otimes T(0,1)^{\otimes w_1}, where (w_0,w_1)=closure[i], v = closure[k]
one = [] #vector (1,0,0,.....0) of length len(closure)
for i in range(len(closure)):
    one.append(0)
one[0]=1
one = Matrix(one)
for i in range(len(closure)):
    power.append((pow_mat[i]*one).tolist())

m = [] #m[i][k] = power[i][k][0]
for i in range(len(closure)):
    r = []
    for j in range(len(closure)):
        r.append(power[i][j][0])
    m.append(r)


# In[16]:


X=  symbols('X')
Y = symbols('Y')

M = Matrix(m)
B_XY = []  #B_XY[i] = X^{w_0}*Y^{w_1} where closure[i]=(w_0,w_1)
for v in closure:
    B_XY.append(X**(v[0])* Y**(v[1]))




b= Matrix(B_XY)
res = M.LUsolve(b) #res[i] is the polynomial f_w(X,Y), such that f_w([T(1,0)], [T(0,1)])=[T(w)] in the Grothendieck ring, where closure[i]=w
#solving linear equation power*res=B_XY, i.e. X^{w_0}*Y^{w_1} = \sum m_{v,w}*f_w, where
#[T(0,1)]^{w_0}*[T(1,0)]^{w_1} = \sum m_{v,w}*[T(w)]


# In[35]:


W_affOrbit_cache = {v: W_affOrbit(v) for v in proj} #dictionary for W_aff-orbits of v for v in proj

proj_idx = {w: i for i, w in enumerate(proj)} #dictionary for proj, to quickly retrieve the index of w in proj

closure_idx = {w: i for i, w in enumerate(closure)}


def matrix_cut(M): #takes a square matrix indexed by elements of closure, returns a square matrix indexed by elements of proj
    #with respect to the inclusion proj\subset closure
    Mc = []
    ind = []
    for w in proj:
        i = closure_idx[w]
        ind.append(i)     
    for i in ind:
        row = []
        for j in ind:
            row.append(M[i][j])
        Mc.append(row)
    return Mc

def mat_eval(poly): #takes a polynomial poly in X and Y, returns poly(Mat10, Mat01)
    x = Matrix(Mat10)
    y = Matrix(Mat01)
    M = eye(len(closure)) - eye(len(closure))
    for a in range(len(closure)):
        for b in range(len(closure)):
            c = poly.coeff(X,a).coeff(Y,b)
            if c!=0:
                if a==0 and b==0:
                    M+= c*eye(len(closure))
                else:
                    M+= c*(x**a * y**b)
    return M.tolist()

#Computing matrices of multiplication by T(a,b) as polynomials of Mat10 and Mat01.

pmat = [] #List whose ith entry pmat[i] is M(w) = matrix of multiplication by P(w),
#where proj[i]=w (here P(w) is the image of T(w) in the quotient category)

for i,v in enumerate(proj):
    poly = res[closure_idx[v]]
    mat = matrix_cut(mat_eval(poly))
    pmat.append(Matrix(mat))

#Computing matrices of multiplication by simple objects L(a,b) (in the basis T(c,d), (c,d) in proj)

double_lmat = [] #List whose ith entry double_lmat[i] is 2 times the matrix of multiplication by L(w), where proj[i]=w 
#(here L(w) is the simple, s.t. P(w) is its projective cover)
#Computation relies on the following relations in the Grothendieck ring. Let w be in the interior of alcove Ai, with i = 1,2,...,8. 
#Let w_0, w_1, .., w_7 be the representatives of w in A_1, ..., A_7 (i.e. they are in the same W_aff-orbit)
#Then [P(w_0)]=2[L(w_0)]+[L(w_1)]
# [P(w_1)]=[L(w_0)]+2[L(w_1)]+[L(w_2)]
# [P(w_2)]=[L(w_1)]+2[L(w_2)]+[L(w_3)]
# [P(w_3)]=[L(w_2)]+2[L(w_3)]+[L(w_4)]+[L(w_6)]
# [P(w_4)]=[L(w_3)]+2[L(w_4)]+[L(w_5)]
# [P(w_5)]=[L(w_4)]+2[L(w_5)]+[L(w_7)]
# [P(w_6)]=[L(w_3)]+2[L(w_6)]
# [P(w_7)]=[L(w_5)]+2[L(w_7)]

for i,v in enumerate(proj):
    k =0
    for j in range(9):
        if v in Alc_int[j]:
            k = j
    if k == 0:
        double_lmat.append(2*pmat[i])
    else:
        W = W_affOrbit_cache[v]
        
        l=[0,0,0,0,0,0,0,0]
        l[0] = W[1][0]
        i0 = proj_idx[l[0]]
        j0 = closure_idx[W[0][0]]
        l[1] = W[2][0]
        i1 = proj_idx[l[1]]
        l[2] = W[3][0]
        i2 = proj_idx[l[2]]
        l[3] = W[4][0]
        i3 = proj_idx[l[3]]
        l[4] = W[7][0]
        i4 = proj_idx[l[4]]
        l[5] = W[5][0]
        i5 = proj_idx[l[5]]
        l[6] = W[6][0]
        i6 = proj_idx[l[6]]
        l[7] = W[8][0]
        i7 = proj_idx[l[7]]
        FFF = [0,0,0,0,0,0,0,0]
        FF = [0,0,0,0,0,0,0,0]
        FFF[0] = Matrix(matrix_cut(mat_eval(res[j0])))
        FFF[1] = pmat[i0] - 2*FFF[0]
        FFF[2] = pmat[i1] - 2*FFF[1] - FFF[0]
        FFF[3] = pmat[i2] - 2*FFF[2] - FFF[1]
        
        FF[0] = 2*Matrix(matrix_cut(mat_eval(res[j0])))
        FF[1] = 2*(pmat[i0] - FF[0])
        FF[2] = 2*pmat[i1] - 2*FF[1] - FF[0]
        FF[3] = 2*pmat[i2] - 2*FF[2] - FF[1]
        FF[6] = (pmat[i4]-FFF[3])
        FF[4] = 2*pmat[i3] - 2*FF[3] - FF[2] - FF[6]
        FF[5] = 2*pmat[i5]- FF[3] - 2*FF[4]
        FF[7] = 2*pmat[i6] - 2*FF[5] - FF[4]

        double_lmat.append(FF[k-1])

lmat=[f/2 for f in double_lmat] #List whose ith entry double_lmat[i] is the matrix of multiplication by L(w), where proj[i]=w 

Aff_Orb_zero = W_affOrbit((0,0))


idxL0=proj_idx[Aff_Orb_zero[1][0]]
idxL1=proj_idx[Aff_Orb_zero[2][0]]
idxL2=proj_idx[Aff_Orb_zero[3][0]]
idxL3=proj_idx[Aff_Orb_zero[4][0]]
idxL5=proj_idx[Aff_Orb_zero[5][0]]
idxL6=proj_idx[Aff_Orb_zero[6][0]]

weight_L4 = Aff_Orb_zero[7][0]
idxL4 = proj_idx[weight_L4]
weight_L7 = Aff_Orb_zero[8][0]
idxL7 = proj_idx[weight_L7]


      


# In[27]:


#numerical approximations for Frobenius-Perron dimensions  

A10 = np.array(matrix_cut(Mat10), dtype=float)

eival10, eivec10 = np.linalg.eig(A10)


eig10_real = [val.real for val in eival10]

idx10, FP10_float = max(enumerate(eig10_real), key=lambda x: x[1]) #FP10_float is the largest eigenvalue of Mat10
#FP10_float = numerical approximation of the Frobenius-Perron dim of the image of T(1,0) in the quotient category



A01 = np.array(matrix_cut(Mat01), dtype=float)

eival01, eivec01 = np.linalg.eig(A01)




eig01_real = [val.real for val in eival01]

idx01, FP01_float = max(enumerate(eig01_real), key=lambda x: x[1]) 



dimvec_float = []  #dimvec[i] is the FPdim of P(w), where proj[i]=w (here P(w) is the image of T(w) in the quotient category)
for v in proj:
    j = closure_idx[v]
    f = res[j]
    FPP_float = f.subs({X: FP10_float, Y: FP01_float})
    dimvec_float.append(FPP_float)


diml_float = [] #diml[i] is the FPdim of L(w), where proj[i]=w (here L(w) is the simple, s.t. P(w) is its projective cover)
#Computation relies on the following relations in the Grothendieck ring. Let w be in the interior of alcove Ai, with i = 1,2,...,8. 
#Let w_0, w_1, .., w_7 be the representatives of w in A_1, ..., A_7 (i.e. they are in the same W_aff-orbit)
#Then [P(w_0)]=2[L(w_0)]+[L(w_1)]
# [P(w_1)]=[L(w_0)]+2[L(w_1)]+[L(w_2)]
# [P(w_2)]=[L(w_1)]+2[L(w_2)]+[L(w_3)]
# [P(w_3)]=[L(w_2)]+2[L(w_3)]+[L(w_4)]+[L(w_6)]
# [P(w_4)]=[L(w_3)]+2[L(w_4)]+[L(w_5)]
# [P(w_5)]=[L(w_4)]+2[L(w_5)]+[L(w_7)]
# [P(w_6)]=[L(w_3)]+2[L(w_6)]
# [P(w_7)]=[L(w_5)]+2[L(w_7)]

for i,v in enumerate(proj):
    k =0
    for j in range(9):
        if v in Alc_int[j]:
            k = j
    if k == 0:
        diml_float.append(dimvec_float[i])
    else:
        W = W_affOrbit_cache[v]
        l=[0,0,0,0,0,0,0,0]
        l[0] = W[1][0]
        i0 = proj_idx[l[0]]
        j0 = closure_idx[W[0][0]]
        l[1] = W[2][0]
        i1 = proj_idx[l[1]]
        l[2] = W[3][0]
        i2 = proj_idx[l[2]]
        l[3] = W[4][0]
        i3 = proj_idx[l[3]]
        l[4] = W[7][0]
        i4 = proj_idx[l[4]]
        l[5] = W[5][0]
        i5 = proj_idx[l[5]]
        l[6] = W[6][0]
        i6 = proj_idx[l[6]]
        l[7] = W[8][0]
        i7 = proj_idx[l[7]]
        FF = [0,0,0,0,0,0,0,0]
        FF[0] = res[j0].subs({X: FP10_float, Y: FP01_float})
        FF[1] = dimvec_float[i0] - 2*FF[0]
        FF[2] = dimvec_float[i1] - 2*FF[1] - FF[0]
        FF[3] = dimvec_float[i2] - 2*FF[2] - FF[1] 
        FF[6] = 1/2*(dimvec_float[i4]-FF[3])
        FF[4] = dimvec_float[i3] - 2*FF[3] - FF[2] - FF[6]
        FF[5] = dimvec_float[i5]- FF[3] - 2*FF[4]
        FF[7] = dimvec_float[i6] - 2*FF[5] - FF[4]

        diml_float.append(FF[k-1])



FP_cat_float = 0 #FPdim of the whole category = \sum_{simple objects L} FPdim L * FPdim P(L)
for i in range(len(proj)):
    FP_cat_float += dimvec_float[i]*diml_float[i]



# In[28]:


#Exact computations (symbolic) for Frobenius-Perron dimensions of objects in C
q = symbols('q') #primitive 2pth root of unity

def quant(n): #quantum number n = (q^{n}+q^{-n})/(q+q^{-1})
    num, r = Poly(q**(2*n) - 1, q).div(Poly(q**2-1, q))
    num = num.as_expr()
    return num*(q**(1-n))

units =[]
for i in range(2*p):
    if math.gcd(i, 2*p) == 1:
        units.append(i)


FP01 = 1+2*quant(3) #hypothetic FPdim of (0,1)

FP10 = quant(5)+3*quant(3) #hypothetic FPdim of (1,0)

GG = Poly(cyclotomic_poly(2*p, q), q)

def modout(f): #returns the remainder of the polynomial f in q modulo (q^p+1)/(q+1)
    F = Poly(f*q**(200*p), q)
    R = F.rem(GG)
    R = R.as_expr()
    return R

dimvec = []  #dimvec[i] is the FPdim of P(w), where proj[i]=w (here P(w) is the image of T(w) in the quotient category)
#under the assumption that FPdims of (0,1) and (1,0) are FPdim01 and FPdim10
for v in proj:
    j = closure_idx[v]
    f = res[j]
    FPP = f.subs({X: FP10, Y: FP01})
    dimvec.append(simplify(modout(FPP)))


                


#Computing dimensions of simple modules
double_diml = []


for i,v in enumerate(proj):
    k =0
    for j in range(9):
        if v in Alc_int[j]:
            k = j
    if k == 0:
        double_diml.append(2*dimvec[i])
    else:
        W = W_affOrbit_cache[v]
        
        l=[0,0,0,0,0,0,0,0]
        l[0] = W[1][0]
        i0 = proj_idx[l[0]]
        j0 = closure_idx[W[0][0]]
        l[1] = W[2][0]
        i1 = proj_idx[l[1]]
        l[2] = W[3][0]
        i2 = proj_idx[l[2]]
        l[3] = W[4][0]
        i3 = proj_idx[l[3]]
        l[4] = W[7][0]
        i4 = proj_idx[l[4]]
        l[5] = W[5][0]
        i5 = proj_idx[l[5]]
        l[6] = W[6][0]
        i6 = proj_idx[l[6]]
        l[7] = W[8][0]
        i7 = proj_idx[l[7]]
        FFF = [0,0,0,0,0,0,0,0]
        FF = [0,0,0,0,0,0,0,0]
        FFF[0] = modout(res[j0].subs({X: FP10, Y: FP01}))
        FFF[1] = dimvec[i0] - 2*FFF[0]
        FFF[2] = dimvec[i1] - 2*FFF[1] - FFF[0]
        FFF[3] = dimvec[i2] - 2*FFF[2] - FFF[1]
        
        FF[0] = 2*modout(res[j0].subs({X: FP10, Y: FP01}))
        FF[1] = 2*(dimvec[i0] - FF[0])
        FF[2] = 2*dimvec[i1] - 2*FF[1] - FF[0]
        FF[3] = 2*dimvec[i2] - 2*FF[2] - FF[1]
        FF[6] = (dimvec[i4]-FFF[3])
        FF[4] = 2*dimvec[i3] - 2*FF[3] - FF[2] - FF[6]
        FF[5] = 2*dimvec[i5]- FF[3] - 2*FF[4]
        FF[7] = 2*dimvec[i6] - 2*FF[5] - FF[4]

        double_diml.append(simplify(FF[k-1]))

diml=[f/2 for f in double_diml]




#Computing FPdim(C)
FPdimC = 0
for i in range(len(proj)):
    FPdimC += dimvec[i]*diml[i]

FPdimC = modout(FPdimC)

#Decomposing polynomials in q into sums of quantum numbers for p=7
def qn(poly):
    po = modout(poly)
    a = po.coeff(q,4)
    b = po.coeff(q,2)
    c = po.coeff(q,0)
    return [c-b,b-a,a]

dimvec_qn=[]
diml_qn=[]

for i in range(len(proj)):
    dimvec_qn.append(qn(dimvec[i]))
    diml_qn.append(qn(diml[i]))




# In[42]:


#Searching for possible FP dimensions of commutative exact algebras for p=7

def Galois1(poly):  #First Galois conjugate
    return poly.subs({q: q**3})

def Galois2(poly): #Second Galois conjugate
    return poly.subs({q:q**5})
    
def norm(poly): #Norm 
    return modout(poly*Galois1(poly)*Galois2(poly))

alpha = modout(quant(3)+quant(5))

z = np.cos(np.pi/p)+np.sin(np.pi/p)*1j #numeric value of q


      
#Let D be the de-equivariantization of C with respect to Rep(S_3) (denoted by \overline C in the paper)
FPdimD = FPdimC/6



#We are searching for numbers d=r+s*alpha such that d^2<FPdim(D) (we have 55^2<DPdim(D)<56^2) and norm(d) divides 7^7.
#Note that if s=0 then r=0,7,or 49.
#Note that since alpha>4 and norm(alpha)=1, if r=0 then s=0,7.


possible_dims=[(1,0),(7,0),(49,0),(0,1),(0,7)]

FPD = re(FPdimD.subs({q:z}))

for r in range(1,56):
    n=int((56-r)/4)
    for s in range(1,n+1):
        d = r+s*alpha
        d_f = re(d.subs({q:z}))
        norma=norm(d)
        if d_f**2<= FPD:
            if abs(norma) == 1 or abs(norma)== 7 or abs(norma) == 7**2 or abs(norma) == 7**3:
                possible_dims.append((r,s))




# In[50]:


#Printing the results
#printing polynomials
print(f'Below are the computational results used in the paper.') 
print(f'In what follows the fundamental weights are ordered in a way that (1,0) is the highest weight of the 14-dimensional simple representation of g, and (0,1) is the highest weight of the 7-dimensional one.')
print(f'Let X=[T(1,0)], Y=[T(0,1)] be the classes in the Grothendieck ring [C] of C. Let q be a primitive 14th root of unity.')
print(f'(1) Expressing [T(a,b)] as a polynomial of X and Y:') 
for i,v in enumerate(closure):
    if v in proj:    
        print(f'[T({v[0]},{v[1]})] = {(res[i])}')

print(f'(2) Computing Frobenius-Perron dimensions.')
print(f' (2.1) Dimensions of projective objects:')

for i,v in enumerate(proj):
    qq  = dimvec_qn[i]
    print(f'FPdim(T({v[0]},{v[1]})) = {qq[0]} + {qq[1]}*[3] + {qq[2]}*[5] {'\u2248'} {dimvec_float[i]}')

print(f' (2.2) Dimensions of simple objects. In what follows L(a,b) denotes the simple head of T(a,b) in C.')

for i,v in enumerate(proj):
    qq = diml_qn[i]
    print(f'FPdim(L({v[0]},{v[1]})) = {qq[0]} + {qq[1]}*[3] + {qq[2]}*[5]  {'\u2248'} {diml_float[i]}')

print(f' (2.3) Frobenius Perron dimension of the category C:')

qq = qn(FPdimC)
print(f'FPdim(C) = 294*({qq[0]} + {qq[1]}*[3] + {qq[2]}*[5]) {'\u2248'} {FP_cat_float}')

print(f'(3) Tensor products of simple objects.')
print(f'Let L_0,...,L_7 denote the simple objects in the principal block. So that L_4 = L(4,0), L_7 = L(0,9).')
print(f'Let M(L_i) denote the matrix of multiplication by [L_i] in [C].')
print(f'(3.1) Multiplication by L_4 and L_7:')
matL4=lmat[idxL4].tolist()
matL7=lmat[idxL7].tolist()
print(f'M(L_4)=[')
for i in range(len(proj)):
    print(matL4[i])
print(f']')
 
print(f'M(L_7)=[')
for i in range(len(proj)):
    print(matL7[i])
print(f']')
print(f'(3.2) Concrete computations for tensor products of L_i by P_j:')
matL1=lmat[idxL1].tolist()
matL2=lmat[idxL2].tolist()
idxs = [idxL0, idxL1, idxL2, idxL3, idxL4, idxL5, idxL6, idxL7]


counter=0
string = f""

for i in range(len(proj)):
    if matL1[i][idxL0] != 0:
        if i in idxs:
            j = idxs.index(i)
            if counter == 0:
                string += f"{matL1[i][idxL1]}*[P_{j}]"
            else:
                string += f" + {matL1[i][idxL1]}*[P_{j}]"
                
        else:
            if counter == 0:
                string +=f"{matL1[i][idxL1]}*[T({proj[i][0]},{proj[i][1]})]"
            else:
                string += f" + {matL1[i][idxL1]}[T({proj[i][0]},{proj[i][1]})]"
                
        counter += 1

print(f'(a) [L_1]*[P_0] = {string}') 


counter=0
string = f""

for i in range(len(proj)):
    if matL1[i][idxL1] != 0:
        if i in idxs:
            j = idxs.index(i)
            if counter == 0:
                string += f"{matL1[i][idxL1]}*[P_{j}]"
            else:
                string += f" + {matL1[i][idxL1]}*[P_{j}]"
                
        else:
            if counter == 0:
                string +=f"{matL1[i][idxL1]}*[T({proj[i][0]},{proj[i][1]})]"
            else:
                string += f" + {matL1[i][idxL1]}[T({proj[i][0]},{proj[i][1]})]"
                
        counter += 1

print(f'(b) [L_1]*[P_1] = {string}') 



counter=0
string = f""

for i in range(len(proj)):
    if matL2[i][idxL1] != 0:
        if i in idxs:
            j = idxs.index(i)
            if counter == 0:
                string += f"{matL2[i][idxL1]}*[P_{j}]"
            else:
                string += f" + {matL2[i][idxL1]}*[P_{j}]"
                
        else:
            if counter == 0:
                string +=f"{matL2[i][idxL1]}*[T({proj[i][0]},{proj[i][1]})]"
            else:
                string += f" + {matL2[i][idxL1]}[T({proj[i][0]},{proj[i][1]})]"
                
        counter += 1

print(f'(c) [L_2]*[P_1] = {string}') 

print(f'(4) Proofs by assertion. We ran the computation to assert the following statements.')

print(f'(4.1) 1+2[3] is the largest eigenvalue of the matrix M(T(0,1)) of multiplication by [T(0,1)] and 3[3]+[5] is the largest eigenvalue of M(T(1,0)).')
print(f'Remark. This assertion is necessary because python cannot find exact symbolic expressions for eigenvalues of 23-by-23 matrices.')
print(f'We need to check that our guess for the exact value of FPdim(T(0,1))=1+2[3] and FPdim(T(1,0))=3[3]+[5] is correct.')

FP01 = 1+2*quant(3) #hypothetic FPdim of T(0,1)

FP10 = quant(5)+3*quant(3) #hypothetic FPdim of T(1,0)

#Checking that FP01=1+2[3] really is the FPdim of T(0,1), and FP10=3[3]+[5] is the FPdim of T(1,0):
z = np.cos(np.pi/p)+np.sin(np.pi/p)*1j #numeric value of q

#Recall that eig01_real is the list of numerical approximations of real parts of eigenvalues of M(T(0,1)), and eig10_real is a similar list for M(T(1,0)).
diffs = [] #List of absolute values of differences between the numerical value of FP01 and all lambda in eig01_real.
for lam in eig01_real:
    diffs.append(abs(lam - simplify(FP01.subs({q:z}))))

idx_min, dif_min = min(enumerate(diffs), key=lambda x: x[1])    #Minimal difference in diffs

#Recall that idx01 is the index of the numericall approximation of FP01 in eig01_real.
assert idx_min == idx01 and dif_min < 10**(-9) #asserts that FP01(z) is numerically almost the same as FP01_float 
#and FP01_float is the only eigenvalue satisfying this
#Thus, it is enough to assert that FP01 really is an eigenvalue of M(T(0,1))

diffs = []
for lam in eig10_real:
    diffs.append(abs(lam - simplify(FP10.subs({q:z}))))

idx_min, dif_min = min(enumerate(diffs), key=lambda x: x[1])    

#Recall that idx10 is the index of the numericall approximation of FP10 in eig10_real.
assert idx_min == idx10 and dif_min < 10**(-9) #asserts that FP10(z) is numerically almost the same as FP10_float 
#and FP10_float is the only eigenvalue satisfying this
#Thus, it is enough to assert that FP10 really is an eigenvalue of Mat01


M01 = Matrix(matrix_cut(Mat01)) #M(T(0,1))
M10 = Matrix(matrix_cut(Mat10)) #M(T(1,0))
ve = Matrix(diml)   #diml is the vector of dimensions of simple modules
VE10 = (modout(FP10)*ve).tolist() #FP10*diml
VE01 = (modout(FP01)*ve).tolist() #FP01*diml
ve10 = (M10*ve).tolist() #M(T(1,0))*diml
ve01 = (M01*ve).tolist() #M(T(0,1))*diml



#Asserting that FP10=3[3]+[5] is an eigenvalue of M(T(1,0)) with eignevector diml
assert all(modout(VE10[i][0]-ve10[i][0])==0
           for i in range(len(proj)))


#Asserting that FP01 = 1+2[3] is an eigenvalue of M(T(0,1)) with eigenvector diml
assert all(modout(VE01[i][0]-ve01[i][0])==0
           for i in range(len(proj)))

print(f'Assertion complete.')

print(f'(4.2) L_4 is central.')
print(f'To prove this we need to assert that if [T(v)] is a summand of [L_4]*[T(w)] then weights w and v are in the same W_aff orbit.')

#Checking that L_4 is in the symmetric center of C. 
#For this, we check that if L_4\otimes T(w) contains T(v) as a summand then w and v are linked.



for i in range(len(proj)):
    for j in range(len(proj)):
        if matL4[i][j] != 0:
            w = proj[j]
            v = proj[i]
            assert is_linked(w,v)

print(f'Assertion complete.')

print(f'(5) FP-dimensions in the de-equivariantization D of C.')
print(f'(5.1) FPdim of the category D.')

print(f'Numerically FPdim(D) = {re(simplify(FPdimD.subs({q:z})))}')

print(f'Square root of FPdim(D) is {sqrt(re(simplify(FPdimD.subs({q:z}))))}')

print(f'Norm of FPdim(D) is {norm(FPdimD)}')

print(f'Note that 7^7 = {7**7}')

print(f'(5.3) FP-dimensions of simple objects in the principal block of D.')
print(f'Let Y(L_i) denote Fun(S_3)\otimes L_i. Recall that Y(L_2) is the direct sum of three simple modules Y_i(L_2), i=1,2,3, of the same FP-dim.')
print(f'Let alpha = [3] + [5].')
qq = qn(diml[idxL1])
qqq = qn(diml[idxL2])

print(f' FPdim(Y(L_0)) = 1;')
print(f' FPdim(Y(L_1)) = {qq[0]} + {qq[1]}*[3] + {qq[2]}*[5] = 2+3*alpha;')
print(f' FPdim(Y_i(L_2)) = FPdim(L_2)/3 = {qqq[0]/3} + {qqq[1]/3}*[3]+{qqq[2]/3}*[5] = alpha,')



print(f'(5.2) Possible FP-dims of exact commutative algebras in the principal block of D.')
print(f'Below is the list of all numbers d of the form r + s*alpha satisfying')
print(f' (a) Norm(d) is 7^a or -7^a for some a<4,')
print(f' (b) d is not larger than the square root of FPdim(D).')

print(f'Possible dimensions of exact commutative algebras in the principal block of D are:')
for (r,s) in possible_dims:    
    print(f'{r} + {s}*alpha')


print(f'(5.3) Galois conjugates.')
print(f'For all possible dimensions d above consider the number c = FPdim(D)/d^2.')
print(f'Below is the computation of Galois conjugates of c for all possible dimensions except 1, 7, 49, alpha, and 7*alpha.')
FP=re(simplify(FPdimD.subs({q:z})))
FP1=re(simplify(FPdimD.subs({q:z**3})))
FP2=re(simplify(FPdimD.subs({q:z**5})))

for j in range(5, len(possible_dims)):
    (r,s)=possible_dims[j]
    d= r+s*alpha
    qu = re(simplify(d.subs({q:z})))
    q1= re(simplify(d.subs({q:z**3})))
    q2= re(simplify(d.subs({q:z**5})))
    print(f'Galois conjugates for FPdim(D)/({r} + {s}*alpha)^2:')
    print(f'{FP/(qu**2)} (trivial)')
    print(FP1/(q1**2))
    print(FP2/(q2**2))


