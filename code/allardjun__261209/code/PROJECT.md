Use OpenMM and CALVADOS to simulate a short intrinsically-disordered polymer anchored at one end with a stiff spring, near a cylinder with spatially-uniform attractive charge density. 
Begin with a short IDP that is optimized for benchmarking and proof-of-concept, e.g., Histatin 5. 

Obey git best practices.
If using python, use uv venv and proper reproducibility best practices.
Create a subdirectory for the code, and a subdirectory for reports, including figures, using markdown.
There is an environment variable `$PROJECTDIR` that gives a directory outside the repo that you can use for large artifacts, e.g., pickles, logs and images; be sure to make a subdirectory if using it.

Include easily-confirmed validation runs.
In cases where there is a choice between using the packages' API and building something ab-initio, do both.
The goal of this repo is to built a minimal simulation, which will be used as a starting point for more complex projects.

In the report, include citations to peer-reviewed journal articles as sources.
Prefer short sentences with minimal jargon.
Use semantic line-wrapping.

