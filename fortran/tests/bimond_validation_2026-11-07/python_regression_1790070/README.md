# Regression after the Python pre-commit fixes

Grammar 1790070 tested 9760d0e on the BIMOND development branch. All
53 BIMOND tests and 18 standard CAMB tests passed. The six chart tests
include delayed force response, preservation of the initial state across
steps, and rejection of a singular basis. The first iteration constructs
the inverse used on the following iteration. The code now makes this
initial state explicit.

The tensor and vector checkpoints and the background report match
[1789755](../python_regression_1789755/) byte for byte. The verified
Fortran library from 1777283 was unchanged. Both manifests passed in
the job directory. The artifact manifest also passes here.

The existing hooks ran on the complete tracked tree. Only the final
newline hook exempts two compiler transcripts whose exact bytes are
covered by the original validation manifests. No Python file received
a new exemption. The GitHub workflow triggers and test steps are unchanged.
