# Program to run the MC algorithm for the personality test data

from pylpa import LPA_Bernstein
from numpy import zeros,loadtxt

d = 2            # Degree of Bernstein polynomials
nburnin = 250
nblock = 250
blocks = 10
nsweeps = nblock*blocks
tsample = 2

# Read the data
x = loadtxt("big5.txt",float)

# Create LPA object
lpa = LPA_Bernstein(x,d)

# Burn in and sample in blocks of 2500 sweeps each, colating the values
# of k as we go along.  Note that the MCMC code saves its state each time
# it exits, so that the next call to lpa.sample() automatically resumes
# from where the previous one left off.
print("Burning in...")
lpa.burnin(nburnin)
print("Sampling...")
k = []
for b in range(blocks):
    print("Block",b)
    samples = lpa.sample(nblock,tsample)
    for s in samples: k.append(s.k)

# Make a histogram
MAXBIN = 50
nsamples = nsweeps//tsample
h = zeros(MAXBIN,int)
for kval in k: h[kval] += 1
for kval in range(1,MAXBIN): print(kval,h[kval])
