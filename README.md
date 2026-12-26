# arcroute

**A topological PCB autorouter in Rust that routes with arcs, not on a grid.
Specctra DSN in, Specctra session (SES) out.**

![Fine-pitch area of a board routed by arcroute](docs/images/picocart-detail.png)

*The 0.4 mm pitch microcontroller of the picocart test board. Red: top layer, blue: bottom layer. The
USB pair on the right was routed by hand and kept.*

arcroute first decides only on which side of every pad, via and other wire a wire passes. Then it
pulls all wires tight like rubber bands, as close to the copper as the rules allow. TopoR and SURF
work this way too.

- **Real curves:** straight lines and tangent arcs, no polylines standing in for curves.
- **Rules from the DSN:** net classes, clearances per object type, neck-downs at fine-pitch pads.
- **Clean or open:** a wire that would break a rule is not written; its connection is reported open.
- **Power:** plane fanouts share vias, wire can cost more on chosen layers, layers can be filled.

## Results

Two 100 × 100 mm four-layer boards, checked with KiCad's DRC under the project's own rules:

| Board | Connections | Routing violations | Unconnected | Time | Memory |
|---|---|---|---|---|---|
| picocart: RP2354B C64 cartridge, 2 signal layers | 364 | 0 | 0 | 6:15 min | 3.4 GB |
| programmer: RP2354B board, 3 signal layers, one of them filled ([configuration](programmer.cfg)) | 352 | 0 | 0 | 2:29 min | 1.0 GB |

<details>
<summary>The whole picocart board</summary>

![The whole picocart board routed by arcroute](docs/images/picocart-board.png)

</details>

## Quick start

```
cargo build --release
target/release/arcroute route board.dsn -o board.ses -s board.svg
```

In KiCad: *File → Export → Specctra DSN*, then *File → Import → Specctra Session*. For custom design
rules, planes and an automatic DRC, use the [scripts](docs/details.md#working-with-kicad).

## How it works

1. **Triangulate** the free space of every layer.
2. **Search** a path for each connection through the triangles, priced by its length as a rubber
   band; wires in conflict are ripped up and routed again.
3. **Lay** every wire tight around the copper it passes, and check it against the rules.
4. **Improve:** route connections again while that saves length or vias, then spread the wires out
   where there is room.

Options, configuration and every step in depth: [docs/details.md](docs/details.md)

## Limits

- Work in progress; the two boards above are the only full-size ones so far.
- Minutes, not seconds, for a dense board.
- No differential pairs or length matching (protected wiring from the DSN is kept).
- Through vias only.

## License

[BSD 2-Clause](LICENSE)
