import random, sys
sys.argv = ['x']
exec(open('configs.py').read().split("random.seed(1)")[0])
random.seed(2)
seqs = [([1,1,1,1,1,1,0,0,0],[1,1,1,0,0,0,1,1,1]),
        ([2,1,1,0,0,0,1,1,0],[1,1,1,1,1,1,0,0,0]),
        ([1,1,0,0,1,1,1,1,0],[1,1,1,1,1,0,0,0,1]),
        ([2,0,2,0,1,1,0,0,0],[1,1,0,1,1,1,1,1,1]),
        ([1,1,1,1,0,0,0,0],[0,1,1,2,1,1,0,0])]
for _ in range(6):
    while True:
        n = 9
        k = [random.choice([0,1,1,2]) for _ in range(n)]
        t = [random.choice([0,1,1]) for _ in range(n)]
        if sum(k)%2==0 and sum(t)%3==0 and 4<=sum(k)<=8 and 3<=sum(t)<=9: break
    seqs.append((k,t))
for k,t in seqs: run(k,t)
