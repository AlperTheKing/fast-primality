# Independent project activity

The initial observation froze three dated kernel review queues at 16:33:20 UTC on 27 November 2026. The queue date strings use EST (UTC−5). Each interval records the start and end from the queue log, with a one-second clock resolution. A queue entry still open at the observation cutoff is marked `open_at_snapshot`. The raw status files and their SHA-256 digests are included. [Initial ledger](intervals.json)

The `output_events` records are file-write observations from other review folders and paper builds. Each record identifies its source path and modification time. Individual writes do not establish continuous process occupancy or elapsed CPU time. The two independent kernel review queues provide dated run intervals throughout the scalar campaign. Output files from the small- and medium-width kernel reviews were last written before 09:54 EST. Source paths are relative to the project directory above this crate.

The initial capture used `python3 -B evidence/round2b1/kernel/sibling-activity/initial-freeze.py`. Keep that capture intact. The separate final capture runs `python3 -B evidence/round2b1/kernel/sibling-activity/freeze.py`, writes under `later/` and retains earlier, distinct file-write observations.
