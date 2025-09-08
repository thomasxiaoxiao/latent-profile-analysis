# Program to perform the EM algorithm for the pancreatic biomarkers data

from pylpa import LPA_Gamma
from numpy import loadtxt,argmax

d = 4     # Degree of polynomials
k = 3     # Number of components

# Read the data
x = loadtxt("pancreatic.txt",float)
ni,nj = x.shape

# Create the LPA object
lpa = LPA_Gamma(x,d)

# Run the EM
q,theta = lpa.em(k)

# Calculate the best group for each item
for i in range(ni): print(i,argmax(q[i]))
