# Migration and provenance

2026-12-05. Source repository: `zuizui0223/284b`. Destination: `zuizui0223/kanso`, main. This is a non-destructive, byte-preserving migration of the ecological research snapshots, not a reanalysis or a transfer of the historical 284b confirmatory ledger.

Pinned source heads:
- Core original main (exclusion boundary): [6fa79aa](https://github.com/zuizui0223/284b/tree/6fa79aa89d961d53c031e24cef7cf8e558a5e3a7)
- Demography: [e5c049d](https://github.com/zuizui0223/284b/tree/e5c049dc286f59c63dd96b37665b86efacc9de03)
- Drought experiments: [1de69eb](https://github.com/zuizui0223/284b/tree/1de69ebf4dfd38b2a8b2a7d7dbc828ff4c570393)
- Tree-ring and climate macro analyses: [a8a416b](https://github.com/zuizui0223/284b/tree/a8a416b8a56b560572136c8e6314e7d80f998a8c)
- Satellite extension: [9058006](https://github.com/zuizui0223/284b/tree/9058006f5fe82d5db197dbc6ad49628cbde697b2)
- Other ecology: [frog chorus incubator](https://github.com/zuizui0223/284b/tree/d0dff5dad5853a378e8f93179fc72334207bb8a5), [frog climate cue](https://github.com/zuizui0223/284b/tree/54bbc5bce9e213b5e53d3538cb9dcd0a28eb9c2b), [frog demography](https://github.com/zuizui0223/284b/tree/4e8602895a03610b75257bd93f5aa73db72ca8d1), [standalone frog archive](https://github.com/zuizui0223/284b/tree/8616df05b3dc0d2417e8f2e0f2f91221c2722111).

## Transfer boundaries
Core ecological additions relative to old main are copied at their original docs/results/scripts/config paths. The 66-file satellite extension is copied under archive/satellite; it includes the actual NDVI biological endpoint and the subsequent methodological checks. All copied original workflow YAMLs are inert archives, not activated workflows. Frog material is archived separately, not proposed for integration into the drought manuscript or as a successor to its dedicated repository. If core scripts refer to a local helper already present in old main, copy only the dependency, document it in the manifest. The original invited manuscript and product A/B/C method development are not the active research contents of kanso.

A machine-readable source manifest must give source ref, source path, destination path, blob SHA and byte hash for each transferred file. Source commit IDs inside old decision documents are still source-repository commits. A migrated receipt does not mean every earlier GitHub Actions artifact or locally delivered ZIP is in this repository. Exact upstream URLs, artifact IDs and archive hashes stay intact. Some historical source archives expired or changed; local-only executed code/output ZIPs must be recovered separately if accessible. Do not reconstruct a missing raw file from summary values and call it original.

The migration script checks content hashes, refuses overwrites that differ, and records file counts. This does not constitute rerunning all historical analyses; no new biological inference or confirmatory endpoint is generated.
