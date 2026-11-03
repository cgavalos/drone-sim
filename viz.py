import csv
import numpy as np
import matplotlib.pyplot as plt

rows = []

with open('lorenz.csv', newline='') as fp:
    reader = csv.reader(fp)
    first = True

    for row in reader:
        if first:
            first = False
            continue

        rows.append(list(map(float, row)))

rows = np.array(rows).reshape(-1, 7)

print(rows)

ax = plt.figure().add_subplot(projection='3d')

ax.plot(rows[:, 1], rows[:, 2], rows[:, 3])
plt.show()