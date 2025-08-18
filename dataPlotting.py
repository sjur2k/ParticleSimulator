import matplotlib.pyplot as plt
import numpy as np
dt = 0.001
N = 1001

def dist(p):
    return np.sqrt((p[1][0]-p[0][0])**2+(p[1][1]-p[0][1])**2)

data = np.fromfile("locationData.bin", dtype = np.float64)

timeline = data[:N*2*2].reshape(N,2,2)
timeline2 = data[N*2*2:N*2*2+N]
fig,[ax1,ax2,ax3] = plt.subplots(1,3,figsize = (11,4))
ax1.plot(timeline[0][0][0],timeline[0][0][1],".",color="lightgrey")
ax1.plot(timeline[0][1][0],timeline[0][1][1],".",color="pink")
ax2.plot(0,dist(timeline[0]),".",color="lightgreen")
for i in range(1,len(timeline)-1):
    ax1.plot(timeline[i][0][0],timeline[i][0][1],".",color="grey")
    ax1.plot(timeline[i][1][0],timeline[i][1][1],".",color="red")
    ax2.plot(i*dt, dist(timeline[i]),".",color = "lightgreen")
ax1.plot(timeline[-1][0][0],timeline[-1][0][1],".",color="black")
ax1.plot(timeline[-1][1][0],timeline[-1][1][1],".",color="purple")
ax2.plot(len(timeline)*dt,dist(timeline[-1]),".",color="lightgreen")
ax3.plot(np.arange(len(timeline2))*dt,timeline2)
plt.show()