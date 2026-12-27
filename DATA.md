# Data and credit

Source credit per the [data portal](https://scrollprize.org/data) to Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker and W. Brent Seales, *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, Vesuvius Challenge. [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). See catalog records for specific items.

- [9B](https://scrollprize.org/data_browser/PHerc0009B), [139](https://scrollprize.org/data_browser/PHerc0139), [500P2](https://scrollprize.org/data_browser/PHerc0500P2), [814](https://scrollprize.org/data_browser/PHerc0814), [841](https://scrollprize.org/data_browser/PHerc0841), [1667](https://scrollprize.org/data_browser/PHerc1667) and [172](https://scrollprize.org/data_browser/PHerc0172). PHerc1667 uses only the 2.399 µm ESRF mapping. PHerc0172 is Scroll 5.

## Inputs

Each JSON download manifest in examples gives the original HTTPS address, byte length and SHA-256 for every required file. The demo uses PHerc. 500P2 segment 20250609204953 on scan 20250820143440 (9.362 µm), with surface-m7 L0 predictions dated 20260413222639. The second acquisition is 20250526151718 (2.215 µm) with the published r2 registration. Confirmation uses public mesh coordinates on PHerc. 139, 172 and 1667. The alternate cohort uses 32 additional PHerc. 500P2 segments. The binary masks describe missing-site footprints. Experimental tables contain measurements and locations. No raw scans, original meshes, model weights, compiled solver or upstream implementation are embedded.

Inspect the source terms for the intended use. Any license granted for original software excludes third-party data, predictions, transforms, vendor software and renderings. Users obtain data directly from the official bucket. Renderings use interpolated sections, clipping at 20 and 180 in the tracer viewer, path overlays and scale bars. They preserve the measured signal and should carry the source credit and license.

## Software and disclosure

The native comparison uses [ScrollPrize/villa](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer). The separate benchmark/bridge.cpp is a local call adapter. Python dependencies use their respective licenses. The project owner set the research objective. OpenAI Codex conducted the research, wrote and tested the software, analyzed the results and prepared the documentation. No expert sheet labels or specialist readings are claimed.

The [MIT license](LICENSE) applies to the original software and its documentation. Third-party materials retain their own terms. The measurements in benchmark/ and the missing-site outlines in examples/masks.json are derived from the cited Challenge data. Respect the applicable upstream terms when reusing them.
