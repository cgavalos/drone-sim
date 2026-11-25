# %%
import numpy as np
import matplotlib.pyplot as plt
import csv

rows = []

with open('checkup.csv', newline='') as fp:
    reader = csv.reader(fp)
    first = True

    for row in reader:
        if first:
            header = row
            first = False
            continue

        rows.append(list(map(float, row)))

rows = np.array(rows).reshape(-1, len(header))
tv = rows[:, 0]
px = rows[:, 1]
py = rows[:, 2]
pz = rows[:, 3]
vx = rows[:, 4]
vy = rows[:, 5]
vz = rows[:, 6]
pitch = rows[:, 7]
yaw = rows[:, 8]
roll = rows[:, 9]
sideslip = rows[:, 10]

# dpi=300
ax = plt.figure().add_subplot(projection="3d")
ax.plot(px, py, pz)
# ax.plot(dx, dy, dz)
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
ax.set_aspect("equal", "box")

ax = plt.figure().add_subplot()
plt.plot(px, py)
ax.set_aspect('equal', 'box')
plt.grid()

# ax = plt.figure().add_subplot(projection="3d")
# ax.plot(dx, dy, dz)
# ax.set_xlabel('X')
# ax.set_ylabel('Y')
# ax.set_zlabel('Z')
# ax.set_aspect("equal", "box")

plt.figure()
plt.plot(tv, vx, tv, vy, tv, vz)
plt.legend(['Vx', 'Vy', 'Vz'])
plt.grid()

deg = np.pi / 180

plt.figure()
plt.plot(tv, pitch / deg, tv, yaw / deg, tv, roll / deg, tv, sideslip / deg)
plt.grid()
plt.legend(['Pitch', 'Yaw', 'Roll', 'Sideslip'])
plt.ylabel('Angle (deg)')
plt.xlabel('Time (s)')
# plt.ylim([-180, 180])
# print(tv)
# plt.plot(rows[:, 0], rows[:, 3])
None

plt.show()
