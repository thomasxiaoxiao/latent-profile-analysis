# Program to run the EM algorithm for the wine data set and fine the best
# component assignment for each wine

from pylpa import LPA_Bernstein
from numpy import loadtxt,argmax

d = 4     # Degree of Bernstein polynomials
k = 3     # Number of components

# Read the data
x = loadtxt("wine.txt",float)
ni,nj = x.shape

# Create the LPA object
lpa = LPA_Bernstein(x,d)

# Run the EM algorithm
q,theta = lpa.em(k)

# Calculate the best group for each item
for i in range(ni): print(i,argmax(q[i]))
