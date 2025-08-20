import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import numpy as np
import struct 

def dist(p):
    return np.sqrt((p[1][0]-p[0][0])**2+(p[1][1]-p[0][1])**2)

with open("simData.bin","rb") as f:
    header = f.read(16)
    dt, simSteps, N = struct.unpack("dii",header)
    data = np.frombuffer(f.read(),dtype=np.float64)
numVars = 3
simSteps=simSteps+1
positionData = data[:simSteps*N*2].reshape(simSteps,N,2)
energyData = data[simSteps*2*N:simSteps*(2*N+1)]
cmap = plt.cm.get_cmap("tab10",N)
""" fig,ax1 = plt.subplots(1,1,figsize = (5,5))


for i in range(N):
    ax1.plot(positionData[:,i,0],positionData[:,i,1],".",color = cmap(i))
    ax1.plot(positionData[0,i,0],positionData[0,i,1],".",color = "lightgrey")
    ax1.plot(positionData[simSteps-1,i,0],positionData[simSteps-1,i,1],".",color="black")
#ax2.plot(np.arange(simSteps)*dt,[dist(positionData[i,:N]) for i in range(simSteps)])
fig, ax3 = plt.subplots(1,1,figsize=(6,4))
ax3.plot(np.arange(len(energyData))*dt,energyData)
#ax1.set_xlim(-0.55,0.55)
#ax1.set_ylim(0,1.1)
ax1.set_aspect("equal", adjustable="box")
plt.show() """

fig, ax = plt.subplots(1, 1, figsize=(5, 5))
ax.set_aspect("equal", adjustable="box")

xmin = positionData[..., 0].min()
xmax = positionData[..., 0].max()
ymin = positionData[..., 1].min()
ymax = positionData[..., 1].max()
dx = xmax - xmin
dy = ymax - ymin
pad = 0.05 * max(dx if dx > 0 else 1.0, dy if dy > 0 else 1.0)
ax.set_xlim(xmin - pad, xmax + pad)
ax.set_ylim(ymin - pad, ymax + pad)

scat = ax.scatter(positionData[0, :, 0], positionData[0, :, 1],
                  s=30, c=[cmap(i) for i in range(N)])

# time text
time_text = ax.text(0.02, 0.95, "", transform=ax.transAxes)

# ---- animation funcs ----
def init():
    scat.set_offsets(positionData[0])  # (N,2)
    time_text.set_text(f"t = {0.0:.3f}")
    return scat, time_text

def update(frame):
    scat.set_offsets(positionData[frame])  # update all particle positions
    time_text.set_text(f"t = {frame*dt:.3f}")
    return scat, time_text

anim = FuncAnimation(fig, update, frames=range(simSteps), init_func=init,
                     interval=20, blit=True)

plt.tight_layout()
plt.show()