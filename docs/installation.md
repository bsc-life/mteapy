# Installation

```sh
pip install mteapy
```

Python 3.10 or newer. The bundled Human-GEM route database (`routes.db`, 33 MB) is stored with
[Git LFS](https://git-lfs.com) in the repository. If you install from a clone, install `git-lfs` **before** cloning, or
run `git lfs pull` inside it; otherwise the model is listed as unusable with "is a Git LFS pointer".

```sh
git clone git@github.com:bsc-life/mteapy.git
cd mteapy
pip install -e .
```

`mteapy` depends on [`cobra-netgraph`](https://pypi.org/project/cobra-netgraph/), which `pip` installs automatically.
(`requirements.txt` in the repository installs it from GitHub instead, for development; that needs SSH access.)

## Local visualizer

The visualizer is part of the package (`mteapy.webapp`); its extra dependencies come with the `webapp` extra:

```sh
pip install "mteapy[webapp]"
mtea-web                 # http://127.0.0.1:8765/ ; --port N, --host H
```

Models are looked for in `~/.mteapy/models` and the bundled ones (`MTEAPY_MODELS` adds more). `MTEAPY_GTEX` can point to
a GTEx median-TPM file to offer it as the one-click example.
