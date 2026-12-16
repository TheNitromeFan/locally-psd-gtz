"""Run the packed stdlib replay with data paths separate from its source."""
from pathlib import Path
import importlib.util,sys
if not __debug__:raise RuntimeError('Verification requires Python assertions; do not use -O.')
P=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('packed_empty_replay',P/'empty/verify_search_compact.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.HERE=Path(sys.argv[1]);m.LARGE_DIR=Path(sys.argv[2]);m.RESULT_PATH=Path(sys.argv[3]);sys.argv=['verify_search_compact.py','pilot_gram_1m'];m.main()
