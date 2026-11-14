# OECD QSAR Toolbox 4.9 on Windows

The installer screenshot identifies OECD QSAR Toolbox 4.9. Its official documentation confirms a self-hosted WebAPI (available since 4.5) for chemical search, structures, parameter calculation, profiling, metabolism and data retrieval.

Complete the Toolbox prerequisites, database and application installation using its installation manual. To enable integration, start the separately supplied **Toolbox WebSuite**, or the **LMC.Toolbox.WebAPI.exe** in the Toolbox Server bin folder. Use the actual address displayed by that service. Keep it bound to localhost for a same-laptop integration; do not expose it on the public internet just to connect JILFEMA.

Installing the desktop GUI alone does not start a WebAPI. JILFEMA 1.0.14 now includes the local Toolbox connector built from the supplied WebAPI v6 contract. Follow docs/toolbox-connector.md. The running laptop service still needs a live connection test there. The cloud development workspace cannot access the laptop's localhost. No endpoint paths, ports, credentials or database schemas have been guessed.

Exports remain an alternative integration route. Retain chemical identifiers/structures, endpoint, organism, duration, units, qualifiers, prediction/read-across/experimental status, method/version, applicability and original citations. A representative exported file is needed to implement a reliable Toolbox-specific import, rather than treating every spreadsheet as interchangeable.

Official sources:
- https://qsartoolbox.org/developers/webapi/
- https://qsartoolbox.org/developers/api/
- https://qsartoolbox.org/download/
