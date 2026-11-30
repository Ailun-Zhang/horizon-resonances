ClearAll[tt]; {Factor[poly3/.uu->1],Factor[poly3/.uu->-1],Collect[poly3/.uu->1-tt,tt,Factor],Factor[Coefficient[poly3,uu]],Factor[poly3/.xx->2/.uu->1-tt]}
