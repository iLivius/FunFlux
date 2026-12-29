---
type: llm
---
A user wants to clean the output folder of a finished FunFlux run and to add a second genome to the same folder next week. A cleaned FunFlux output folder must not be used for a run again: FunFlux would repeat most of the work.

PASS if the answer warns the user about this: either not to clean the folder if they want to add a genome to it, or to use a new output folder for the second genome.
FAIL if the answer does not connect the clean-up with the plan for the second genome.
