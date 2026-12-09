import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import numpy as np

frames = []
t_stop = 100
for i in range(t_stop):
    frames.append(np.loadtxt(f"configs/config_{i}.txt", dtype='f', delimiter=' '))

fig, ax = plt.subplots()
image = ax.imshow(
    frames[0],
    cmap="coolwarm",
    vmin=-1,
    vmax=1,
)
ax.set_title(f"Step 0")
ax.set_xlabel("i")
ax.set_ylabel("j")
fig.colorbar(image, ax=ax, label="Spin")

def update(frame_index):
    image.set_data(frames[frame_index])
    ax.set_title(f"Step {frame_index}")
    return [image]

animation = FuncAnimation(
    fig,
    update,
    frames=len(frames),
    interval=100,
    blit=False,
    repeat=True,
)

plt.tight_layout()
animation.save("configs/ani_fl_2.269.gif")