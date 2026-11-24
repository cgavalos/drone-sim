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
            first = False
            continue

        rows.append(list(map(float, row)))

rows = np.array(rows).reshape(-1, 14)
tv = rows[:, 0]
x = rows[:, 1]
y = rows[:, 2]
z = rows[:, 3]

dx, dy, dz = np.diff(x), np.diff(y), np.diff(z)
dt = rows[1,0] - rows[0,0]
dx /= dt
dy /= dt
dz /= dt
# dpi=300
ax = plt.figure().add_subplot(projection="3d")
ax.plot(x, y, z)
ax.plot(dx, dy, dz)
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
ax.set_aspect("equal", "box")


plt.figure()
plt.plot(tv[:-1], np.sqrt(dx**2 + dy**2 + dz**2))
print(tv)
# plt.plot(rows[:, 0], rows[:, 3])
plt.show()

