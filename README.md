# EpicCO: Capacitated Vehicle Routing

The solver that [EpicCO](https://github.com/ZHANG-NI/EpicCO) produced for the capacitated vehicle routing problem, starting from HGS-CVRP (T. Vidal, Computers & Operations Research, 2022; https://github.com/vidalt/HGS-CVRP).

## Run

```
mkdir -p bin
bash build.sh bin
bin/solver <instance> <solution> -t <seconds> -seed <seed>
```

The runs of the paper add `-round 1` to the run command (rounded distances).
## Citation

If you find our solvers or code useful in your research, you can cite our work as follows:

```bibtex
@misc{zhang2026epiccoevolvingfrontiersolvers,
    title={EpicCO: Evolving Frontier Solvers for Combinatorial Optimization with LLM Agents},
    author={Ni Zhang and Kuan Xu and Zhiguang Cao},
    year={2026},
    eprint={2612.02477},
    archivePrefix={arXiv},
    primaryClass={cs.NE},
    url={https://arxiv.org/abs/2612.02477}
}
```
