import csv
import numpy as np
import matplotlib.pyplot as plt


def show_lorenz():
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


def show_tennis():
    rows = []

    with open('tennis.csv', newline='') as fp:
        reader = csv.reader(fp)
        first = True

        for row in reader:
            if first:
                first = False
                continue

            rows.append(list(map(float, row)))

    rows = np.array(rows).reshape(-1, 8)

    print(rows)

    ax = plt.figure().add_subplot(projection='3d')

    ax.plot(rows[:, 1], rows[:, 2], rows[:, 3])
    ax.set_xlim([-1, 1])
    ax.set_ylim([-1, 1])
    ax.set_zlim([-1, 1])
    ax.set_aspect('equal', adjustable='box')

    ax.plot(rows[:, 4], rows[:, 5], rows[:, 6])

def show_top():
    rows = []
    
    with open('top.csv', newline='') as fp:
        reader = csv.reader(fp)
        first = True

        for row in reader:
            if first:
                first = False
                continue

            rows.append(list(map(float, row)))

    rows = np.array(rows).reshape(-1, 4)

    print(rows)

    ax = plt.figure().add_subplot(projection='3d')

    ax.plot(rows[:, 1], rows[:, 2], rows[:, 3])
    ax.set_xlim([-1, 1])
    ax.set_ylim([-1, 1])
    ax.set_zlim([-1, 1])
    ax.set_aspect('equal', adjustable='box')


def main():
    show_lorenz()
    show_tennis()
    show_top()

    plt.show()


if __name__ == '__main__':
    main()