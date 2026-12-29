# Example data validations

End-to-end runs of `rare-ligand-rank` on published datasets, each executed
blind by an independent agent that was given the inputs, this repository at a
pinned commit and nothing else — no peptide list, no gene list and no
reference to the publication. The recorded output is that run.

The purpose is regression evidence with no tuning toward a known answer:
where published peptides land is measured afterwards, not aimed at.

| arm | dataset | status |
| --- | --- | --- |
| [`fusion/`](fusion/) | 8 ACC and HNSCC samples, PRJNA527992, fusion junctions quantified with Salmon | recorded |
| lincRNA | HCT-116 treated with T1-44 against DMSO | to follow |

Each arm holds the brief the agent followed, the archive it was handed, and
its output under `expected_output/`, together with the agent's own report —
including its criticisms of the tool and of the brief.
