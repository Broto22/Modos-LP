import matplotlib.pyplot as plt
import numpy as np
import scipy.special as sp

i = 1j  # unidade imaginária

A = 1   #Coeficiente de amplitude

phi = np.linspace(-np.pi, np.pi, 100)  #Angulo azimutal
a = 9/2                             #raio da fibra
r = np.linspace(0, a, 100)          #Raio normalizado (0 a 1)
R, Phi = np.meshgrid(r, phi)        #meshgrid para coordenadas polares

S = 5                              #diminui as quantidades de vetores

l = 1                               #ordem

def u(l):                           #raízes de Bessel de ordem l
    return sp.jn_zeros(l, 1)[0]     # Retorna a primeira raiz de Bessel de ordem l

def Bl(l,x):                        #Função de Bessel de ordem l
    return sp.jv(l,x)

X = u(l) * R / a                    #variavel normalizada

#F =    #*np.cos(l*Phi)  #campo elétrico do modo LP_lm


u_l = A*Bl(l,X)*np.cos(l*Phi)
v_l = A*Bl(l,X)*np.sin(l*Phi)  

def Psi(Hh,Vh,Hv,Vv):
    # Compute field components (unpacking polarization vectors [1,0] and [0,1])
    #O primeiro define o Espaço Modal e o segundo define a Polarização.
    F_x = Hh*u_l*1 + Hv*u_l*0 + Vh*v_l*1 + Vv*v_l*0
    F_y = Hh*u_l*0 + Hv*u_l*1 + Vh*v_l*0 + Vv*v_l*1
    N = np.sqrt(np.absolute(Hh)**2 + np.absolute(Vh)**2 + np.absolute(Hv)**2 + np.absolute(Vv)**2)
    print(F_x,F_y)
    return F_x/N, F_y/N

#E_1_x, E_1_y = Psi(1,1,0,0)

#Et_x = np.absolute(E_1_x)**2
#Et_y = np.absolute(E_1_y)**2
#Et = Et_x + Et_y  # Total intensity

# Convert to Cartesian coordinates for plotting
X_cart = R * np.cos(Phi)
Y_cart = R * np.sin(Phi)

#Teste
alpha = np.pi/2   #Modo - Puro ou Mistura
beta = np.pi/2  #Polarização

Ex = np.cos(alpha/2)*u_l
Ey = np.exp(i*beta)*np.sin(alpha/2)*v_l

I = np.absolute(Ex)**2 + np.absolute(Ey)**2

plt.figure(figsize=(10, 10))
plt.pcolormesh(X_cart, Y_cart, I, cmap='viridis')
plt.quiver(X_cart[::S, ::S], Y_cart[::S, ::S], Ex[::S, ::S], Ey[::S, ::S], color='gray', scale=25, width=0.005)
plt.colorbar(label='Intensidade |E|²')
plt.axis('equal')
plt.show()

