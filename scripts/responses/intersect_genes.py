import sys
a = set(open(sys.argv[1]).read().split())
b = set(open(sys.argv[2]).read().split())
c = sorted(a & b)
open(sys.argv[3], "w").write("\n".join(c) + "\n")
print("crispri=%d crisprko=%d common=%d" % (len(a), len(b), len(c)))