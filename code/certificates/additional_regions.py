from phase_extrema_audit import suite
extras=[(9,'.96','.25','.12'),(9,'.94','.35','.12'),(9,'.94','.25','.10'),(10,'.94','.25','.08')]+[(t,'.96',a,d) for t in [10,11] for a,d in [('.25','.08'),('.30','.10')]]
for t,b,a,d in extras:suite(t,64,101,(b,d,a))
