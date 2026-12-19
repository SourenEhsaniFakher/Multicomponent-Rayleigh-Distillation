# Pure-component data provenance

All 21 records used by the numerical model are in `data/properties.csv`.
No live download is performed by the delivered program.

Primary data compilation: Harry Kooijman and Ross Taylor, **ChemSep v8.3 pure
component data (2021)**, as distributed with DWSIM in `chemsep1.xml`.

Retrieved on 2026-12-05 from the DWSIM project's published data file:

https://raw.githubusercontent.com/DanWBR/dwsim/master/DWSIM.Thermodynamics/Assets/Databases/chemsep1.xml

SHA-256 of the complete XML snapshot used for extraction:

`31e72c40b2b3b084161314c3262e227fcdd773c0bf2070bacbae9c5da203533f`

The delivered CSV is an explicitly identified extract and unit conversion, not
an unmodified copy of the complete databank. Tc and omega are retained as in
the source; Pc is converted from Pa to bar by dividing by 100000. Source names
and CAS numbers are retained alongside the assignment names. Normal boiling
points and molecular weights are included for identification and initialization
context; the thermodynamic model itself uses Tc, Pc and omega.

The source XML identifies the Artistic License 2.0:
https://www.perlfoundation.org/artistic-license-20.html

ChemSep project: http://www.chemsep.org/

## Isomer identity checks

| Assignment name | Source name | CAS | Tc / K | Pc / bar | omega |
|---|---|---|---:|---:|---:|
| trans-Decalin | Trans-decahydronaphthalene | 493-02-7 | 687.05 | 28.371 | 0.253611 |
| 1-Methylnaphthalene | 1-methylnaphthalene | 90-12-0 | 772.0 | 36.0 | 0.348 |

Isomer identities and a cross-check of selected critical constants:

https://webbook.nist.gov/cgi/cbook.cgi?ID=C493027&Mask=4

https://webbook.nist.gov/cgi/cbook.cgi?ID=C90120&Mask=4

NIST is used for identity/constant cross-checks here; the CSV's acentric factors
are ChemSep values, not values attributed to the NIST WebBook. No generic
decalin, cis-decalin or 2-methylnaphthalene record was substituted.

## EOS references

Peng, D.-Y.; Robinson, D. B. (1976). A New Two-Constant Equation of State.
Industrial & Engineering Chemistry Fundamentals 15(1), 59-64.
https://doi.org/10.1021/i160057a011

NIST documentation of original, non-translated PR and its mixing rules:
https://trc.nist.gov/TDE/Help/TDE103a/Model_Fitting_Control_Center/Activity_Coefficient_Model_Fitting/BinaryEOS-Peng-Robinson.htm

IDAES documentation of cubic EOS fugacity coefficients and mixing rules:
https://idaes-pse.readthedocs.io/en/stable/explanations/components/property_package/general/eos/cubic.html

The implementation uses the standard alpha function with **sqrt(T/Tc)**,
the coefficients **0.45724**, **0.07780**, and kappa coefficients
**0.37464, 1.54226, -0.26992**, consistently throughout all property and
derivative calculations. Binary interaction parameters are zero, as assigned.
