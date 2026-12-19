"""BioPredict — modular drug-molecule analysis pipeline.

Stages
------
m0_input      resolve name / SMILES / InChI / PDF structure into one canonical record
m1_functional functional groups, chemical ontology, basic physchem
m2_structure3d 3D conformer generation + visualisation payload
m3_labels     label / similar-drug retrieval -> function & mechanism prose
m4_kg         knowledge-graph reasoning -> mechanisms, targets, side effects
m5_report     HTML console + PDF report
"""

__version__ = "0.1.0"
