import json,shlex,subprocess,sys
B='/private/tmp/claude-501/-Users-michelebigi-Development-ASTDYN-IOccultLibrary/45597c66-8a4a-4ff5-9049-bc199c8cad66/scratchpad/astdyn-build'
d=json.load(open(B+'/compile_commands.json'))
e=[x for x in d if x['file'].endswith('test_dut1.cpp')][0]
args=shlex.split(e['command']); src=sys.argv[1]
args=[a for a in args if a!='-c']; args=[src if a==e['file'] else a for a in args]
o=args.index('-o'); args[o+1]=src[:-4]; args+=[B+'/src/libastdyn.dylib','-Wl,-rpath,'+B+'/src','-w']
r=subprocess.run(args,cwd=e['directory'],capture_output=True,text=True); print('build',r.returncode, r.stderr[-1500:])
