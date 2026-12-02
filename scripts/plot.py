import sys

import matplotlib.pyplot as plt
import numpy as np


def main() -> None:
    path = sys.argv[1] if len(sys.argv) > 1 else "results.csv"
    data = np.genfromtxt(path, delimiter=",", names=True)
    names = data.dtype.names
    t = data[names[0]]

    fig, axes = plt.subplots(len(names) - 1, 1, sharex=True, squeeze=False)
    for ax, name in zip(axes[:, 0], names[1:]):
        ax.plot(t, data[name])
        ax.set_ylabel(name)
        ax.grid(True)
    axes[-1, 0].set_xlabel(names[0])
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
