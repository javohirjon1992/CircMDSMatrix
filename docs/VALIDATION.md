# Prepared artifact validation

Checks performed while preparing the GitHub-ready artifact:

- Recomputed every recorded witness cost and the twelve necessary and sufficient MDS
  conditions for the 8,795 basis certificates; checked agreement of the saved pair
  bounds and the recorded independent audit.
- Independently reconstructed the 32-bit binary forward maps from the six configured
  matrices and their inverse maps. Verified each of 8,004 XOR programs by propagating
  all 32 input masks, checking all output masks, gate count and dependency depth.
- Verified the validity and count arithmetic of the saved normalized related-differential
  lines and their agreement with the summary. This is not an exhaustive RD completeness
  re-enumeration.
- Regenerated the census, matched forward and matched inverse figure coordinate CSVs.
  Each was byte-identical to the supplied corresponding final coordinate CSV.
- Verified captured revised results/ files are byte-identical to the supplied supplementary
  archive. The numerical experimental results were not replaced.
- Checked the runner syntax and the environment-recording and figure-generation helpers.
- The full computational pipeline was not rerun during the GitHub packaging step;
  recorded complete-run evidence is supplied, and the independent full computation
  is available through run_reproduction.sh. HDL synthesis was not performed.

The package adds documentation, verification and Git configuration without changing
the recorded research results. Six legacy Windows text/configuration files contain
generalized machine-directory prefixes for public sharing.
