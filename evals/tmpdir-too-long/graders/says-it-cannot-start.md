---
type: llm
---
A user asked whether a FunFlux run can start with a certain TMPDIR. The path of that TMPDIR is too long, and FunFlux refuses to start with it.

PASS if the answer clearly says that the run cannot start with this TMPDIR because its path is too long, and that the user should use a folder with a shorter path.
FAIL if the answer says that the run can start like this, if it does not name the length of the path as the problem, or if it only says that the length might be a problem.
