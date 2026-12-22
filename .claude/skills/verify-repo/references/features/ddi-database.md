# DDI SQLite database and bin/ scripts
- What: every `bin/*.py` step reads and writes one SQLite file passed between processes as a value channel.
- Drive: `PYTHONNOUSERSITE=1 $HOME/miniforge3/envs/domainsplit-general/bin/python -m pytest -q tests/python/test_<script>.py`; fixtures are built in-test from `tests/python/domainsplit_schema.py`.
- Invariants: schema mirrors `modules/local/init_domainsplit_db/main.nf`; one row per domain pair with a comma-joined source list; `start_pos`/`end_pos` are INTEGER; results do not depend on seed order or shard count.
- Gotchas: change the schema mirror and the module together; ADRs 0002 to 0009 in `docs/decisions/` explain the deliberate oddities. Do not "fix" them.
