# Program to run the MC algorithm for the pancreatic biomarkers data set

from pylpa import LPA_Gamma
from numpy import empty,loadtxt
import matplotlib.pyplot as plt
import matplotlib.cm as cm

d = 4             # Degree of gamma polynomials
nburnin = 5000
nsweeps = 50000
tsample = 2

# Read the data
x = loadtxt("pancreatic.txt",float)
ni,nj = x.shape

# Create LPA object
lpa = LPA_Gamma(x,d)

# Burn in and sample
print("Burning in...")
lpa.burnin(nburnin)
print("Sampling...")
samples = lpa.sample(nsweeps,tsample)

# Find the MAP estimate of the number of classes
klist = list()
for s in samples: klist.append(s.k)
kmap = max(set(klist),key=klist.count)

# Calculate consensus matrix
print("Calculating consensus matrix...")
C = lpa.cmatrix(samples)

# Calculate and save consensus clustering
print("Calculating consensus clustering...")
c = lpa.consensus(samples,kvalue=kmap,cmatrix=C)

# Calculate ordering that puts the respondents in block-diagonal order
print("Rearranging matrix...")
order = list()
gset = empty(kmap,set)
for r in range(kmap): gset[r] = set()
for i in range(ni): gset[c.g[i]].add(i)
for r in range(kmap):
    for i in gset[r]: order.append(i)

# Switch rows and columns of C to put them in this order
Cperm = empty([ni,ni],float)
for i in range(ni):
    ip = order[i]
    for j in range(ni):
        jp = order[j]
        Cperm[i,j] = C[ip,jp]

# Make a plot
plt.imshow(Cperm,vmin=0.0,vmax=0.8)
plt.set_cmap(cm.hot_r)
plt.axis("off")
cb = plt.colorbar()
cb.set_label(label="Coincidence rate",labelpad=20)
plt.show()
