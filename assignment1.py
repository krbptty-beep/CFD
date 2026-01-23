import numpy as np
import matplotlib 
import matplotlib.pyplot as plt

#domain
L =10
W =10
s = (10 ,10)
A  = 0.001
k = 0.1
h = L/(s[0] - 1)
#BCs
#case1 Dirichlett (T specified)
#T_n = 100
#T_s = 100
T_w = 50
T_e = 50

#base case
s = (s[0]+1,s[0]+1)
grid = np.zeros(s)


n = 0 
while n <= 100:
    
    # --- Ghost cells ---
    # Neumann (Top & Bottom)
    grid[0, 1:-1]  = grid[1, 1:-1]    # Top
    grid[-1, 1:-1] = grid[-2, 1:-1]   # Bottom

    # Dirichlet (Left & Right)
    grid[1:-1, 0]  = 2*T_w - grid[1:-1, 1]   # West
    grid[1:-1, -1] = 2*T_e - grid[1:-1, -2]  # East    

    for i in range(1,len(grid)-1):
        for j in range(1,len(grid)-1):
            a_E = np.float64(k*A/h)
            a_W = np.float64(k*A/h)
            a_N = np.float64(k*A/h)
            a_S = np.float64(k*A/h)
            
            a_P = a_E + a_W + a_N + a_S

           
            
            grid[i,j]= (a_E*grid[i,j+1]  + a_W*grid[i,j-1] + a_N*grid[i-1,j] + a_S*grid[i+1,j])/a_P
    
    n+=1
T = grid[1:-1, 1:-1]
print(T)

#solver using ghost cell method

plt.figure(figsize=(6, 5))
plt.imshow(T, extent=[0, L, 0, W], origin='lower', cmap='plasma')
plt.colorbar(label='Temperature')
plt.title("2D Steady-State Heat (FVM)")
plt.show()


#grid[0,:]  = T_n
#grid[9,:]  = T_s
#grid[:,0]  = T_w 
#grid[:,9]  = T_e
#print(grid)


plt.close('all')

del grid, T

import gc
gc.collect()

