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

`mteapy` depends on [`cobra-netgraph`](https://github.com/migp11/cobra-netgraph). Until it is released on PyPI, install it
first from its repository (`pip install -r requirements.txt` does it, and needs SSH access).

The local visualizer lives in the repository (`webapp/`) and is not part of the wheel. Its extra dependencies are
installed with `pip install -e ".[webapp]"`; start it with `cd webapp && python -m uvicorn server:app`.
