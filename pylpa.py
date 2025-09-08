# Python wrapper for latent profile analysis using the algorithms
# from Newman (2025)
#
# Written by Mark Newman  20 JAN 2025

import ctypes
import sys
import os
from numpy import array,empty,zeros,ones,ctypeslib,int32
from scipy.stats import beta,gamma
from random import getrandbits,randrange

# Constants
DEFAULT_MAXITER = 10000     # Default maximum iterations of EM algorithm
DEFAULT_TOLERANCE = 1e-10   # Default tolerance for convergence

# Helper function for cross-platform library loading
def _load_library(lib_base_name):
    """Load a shared library with platform-appropriate extension and fallbacks."""
    # Define possible extensions for each platform
    extensions = {
        'darwin': ['.so', '.dylib'],  # macOS: try .so first for compatibility
        'linux': ['.so'],
        'win32': ['.dll', '.so']      # Windows: try .dll first, .so as fallback
    }
    
    # Get extensions for current platform, default to .so
    platform_exts = extensions.get(sys.platform, ['.so'])
    
    # Try each extension
    for ext in platform_exts:
        lib_path = f"./{lib_base_name}{ext}"
        if os.path.exists(lib_path):
            try:
                return ctypes.cdll.LoadLibrary(lib_path)
            except OSError as e:
                continue  # Try next extension
    
    # If we get here, no library was found or loadable
    raise FileNotFoundError(
        f"Could not find or load {lib_base_name} library. "
        f"Tried extensions: {platform_exts} "
        f"Please run 'make' to build the libraries first."
    )


# Class to store a single Monte Carlo state or sample
class State():
    def __init__(self,k=None,g=None,h=None):
        self.k = k
        if g is not None: self.g = array(g,int32)
        if h is not None: self.h = array(h,int32)


# Wrapper class for C library functions to perform LPA
class LPA():

    # Constructor
    def __init__(self,phi,nt):

        # Set up parameters
        self.phi = array(phi,float)
        self.nt = array(nt,int32)
        self.ni,self.nj,self.tdim = self.phi.shape
        seed = 0
        while seed==0: seed = getrandbits(32)
        self.seed = ctypes.c_uint32(seed)

        # Load the EM library (always required)
        try:
            self.libemlpa = _load_library("libemlpa")
        except FileNotFoundError as e:
            raise RuntimeError(f"Cannot load EM library: {e}")
            
        # Load the Monte Carlo library (only when needed)
        self.libblpa = None
        try:
            self.libblpa = _load_library("libblpa")
        except FileNotFoundError:
            # MCMC library not available - will be loaded on demand
            pass

        # Setup EM library function signatures
        self._setup_em_functions()
        
        # Setup MCMC library function signatures (if available)
        if self.libblpa:
            self._setup_mcmc_functions()

    def _ensure_mcmc_loaded(self):
        """Ensure MCMC library is loaded when needed."""
        if self.libblpa is None:
            try:
                self.libblpa = _load_library("libblpa")
                self._setup_mcmc_functions()
            except FileNotFoundError as e:
                raise RuntimeError(
                    f"Monte Carlo library not available: {e}\n"
                    f"This is required for MCMC methods like sample(), burnin(), etc.\n"
                    f"Please run 'make' to build all libraries, or install GCC on macOS."
                )
    
    def _setup_em_functions(self):
        """Setup EM library function signatures."""
        # Function emlpa_em()
        self.libemlpa.emlpa_em.argtypes = [
            ctypes.c_int32,                            # k
            ctypes.c_int32,                            # ni
            ctypes.c_int32,                            # nj
            ctypeslib.ndpointer(dtype=int32),          # nt[]
            ctypes.c_int32,                            # tdim
            ctypeslib.ndpointer(dtype=float,ndim=3),   # phi[][nj][tdim]
            ctypes.POINTER(ctypes.c_uint32),           # *seedp
            ctypes.c_int32,                            # maxiter
            ctypes.c_double,                           # tolerance
            ctypeslib.ndpointer(dtype=float,ndim=2),   # q[][k]
            ctypeslib.ndpointer(dtype=float,ndim=3) ]  # theta[][nj][tdim]
        self.libemlpa.emlpa_em.restype = None

    def _setup_mcmc_functions(self):
        """Setup MCMC library function signatures."""
        # Function blpa_mcmc()
        self.libblpa.blpa_mcmc.argtypes = [
            ctypes.c_int32,                            # ni
            ctypes.c_int32,                            # nj
            ctypeslib.ndpointer(dtype=int32),          # nt[]
            ctypes.c_int32,                            # tdim
            ctypeslib.ndpointer(dtype=float,ndim=3),   # phi[][nj][tdim]
            ctypes.POINTER(ctypes.c_int32),            # *kp
            ctypeslib.ndpointer(dtype=int32),          # g[]
            ctypeslib.ndpointer(dtype=int32,ndim=2),   # h[][nj]
            ctypes.POINTER(ctypes.c_uint32),           # *seedp
            ctypes.c_int32,                            # nsweeps
            ctypes.c_int32,                            # tsample
            ctypes.c_int32,                            # permute
            ctypeslib.ndpointer(dtype=int32),          # ksample[]
            ctypeslib.ndpointer(dtype=int32,ndim=2),   # gsample[][ni]
            ctypeslib.ndpointer(dtype=int32,ndim=3) ]  # hsample[][ni][nj]
        self.libblpa.blpa_mcmc.restype = None

        # Function blpa_cmatrix()
        self.libblpa.blpa_cmatrix.argtypes = [
            ctypes.c_int32,                            # ni
            ctypes.c_int32,                            # nsamples
            ctypeslib.ndpointer(dtype=int32),          # k[]
            ctypeslib.ndpointer(dtype=int32,ndim=2),   # g[][ni]
            ctypeslib.ndpointer(dtype=float,ndim=2) ]  # C[][ni]
        self.libblpa.blpa_cmatrix.restype = None

        # Function blpa_consensus()
        self.libblpa.blpa_consensus.argtypes = [
            ctypes.c_int32,                            # ni
            ctypes.c_int32,                            # nsamples
            ctypeslib.ndpointer(dtype=int32),          # k[]
            ctypeslib.ndpointer(dtype=int32,ndim=2),   # g[][ni]
            ctypes.c_int32 ]                           # kvalue
        self.libblpa.blpa_consensus.restype = ctypes.c_int32

        # Function blpa_consensus_pre()
        self.libblpa.blpa_consensus_pre.argtypes = [
            ctypes.c_int32,                            # ni
            ctypes.c_int32,                            # nsamples
            ctypeslib.ndpointer(dtype=int32),          # k[]
            ctypeslib.ndpointer(dtype=int32,ndim=2),   # g[][ni]
            ctypes.c_int32,                            # kvalues
            ctypeslib.ndpointer(dtype=float,ndim=2) ]  # C[][ni]
        self.libblpa.blpa_consensus_pre.restype = ctypes.c_int32

        # Function blpa_mi()
        self.libblpa.blpa_mi.argtypes = [
            ctypes.c_int32,                            # ni
            ctypes.c_int32,                            # nj
            ctypeslib.ndpointer(dtype=int32),          # nt[]
            ctypes.c_int32,                            # nsamples
            ctypeslib.ndpointer(dtype=int32),          # k[]
            ctypeslib.ndpointer(dtype=int32,ndim=2),   # g[][ni]
            ctypeslib.ndpointer(dtype=int32,ndim=3),   # h[][ni[nj]
            ctypeslib.ndpointer(dtype=float) ]         # mi[]
        self.libblpa.blpa_mi.restype = None

        # Function blpa_theta()
        self.libblpa.blpa_theta.argtypes = [
            ctypes.c_int32,                            # ni
            ctypes.c_int32,                            # nj
            ctypeslib.ndpointer(dtype=int32),          # nt[]
            ctypes.c_int32,                            # tdim
            ctypeslib.ndpointer(dtype=float,ndim=3),   # phi[][nj[tdim]
            ctypes.c_double,                           # tolerance
            ctypes.c_int32,                            # k
            ctypeslib.ndpointer(dtype=int32),          # g[]
            ctypeslib.ndpointer(dtype=float,ndim=3) ]  # theta[][nj][tdim]
        self.libblpa.blpa_theta.restype = None

    # Run the EM algorithm
    def em(self,k,maxiter=DEFAULT_MAXITER,tolerance=DEFAULT_TOLERANCE):

        # Create arrays to store the results
        q = empty([self.ni,k],float)
        theta = empty([k,self.nj,self.tdim],float)

        # Call the function
        self.libemlpa.emlpa_em(k,self.ni,self.nj,self.nt,self.tdim,self.phi,
                               ctypes.byref(self.seed),maxiter,tolerance,
                               q,theta)

        return q,theta


    # Main MCMC function for generating samples
    def sample(self,nsweeps,tsample,initial=None,slots=False,permute=True):
        
        # Ensure MCMC library is loaded
        self._ensure_mcmc_loaded()

        # Initialize
        if initial is not None: self.state = initial

        # Create arrays to store the results
        nsamples = nsweeps//tsample
        ksample = empty(nsamples,int32)
        gsample = empty([nsamples,self.ni],int32)
        hsample = empty([nsamples,self.ni,self.nj],int32)

        # Make version of k as a ctypes instance.  This is necessary for
        # the byref() in the function call.
        k_ctypes = ctypes.c_int32(self.state.k)

        # Call the function
        self.libblpa.blpa_mcmc(self.ni,self.nj,self.nt,self.tdim,self.phi,
                               ctypes.byref(k_ctypes),
                               self.state.g,self.state.h,
                               ctypes.byref(self.seed),
                               nsweeps,tsample,permute,
                               ksample,gsample,hsample)

        # Update value of k
        self.state.k = k_ctypes.value

        # Compile the results
        samples = empty(nsamples,State)
        for s in range(nsamples):
            if slots: samples[s] = State(ksample[s],gsample[s],hsample[s])
            else: samples[s] = State(ksample[s],gsample[s])

        return samples


    # Function for initializing Monte Carlo state and performing burn-in.
    # If no initial state is specified, initialize with all individuals
    # in a single class together and random slots.
    def burnin(self,nsweeps,initial=None):
        # Ensure MCMC library is loaded
        self._ensure_mcmc_loaded()
        if initial is None:
            self.state = State()
            self.state.k = 1
            self.state.g = zeros(self.ni,int32)
            self.state.h = empty([self.ni,self.nj],int32)
            for i in range(self.ni):
                for j in range(self.nj):
                    self.state.h[i,j] = randrange(self.nt[j])
        else:
            self.state = initial
        self.sample(nsweeps,nsweeps+1)


    # Calculate consensus matrix for a set of samples
    def cmatrix(self,samples):
        # Ensure MCMC library is loaded
        self._ensure_mcmc_loaded()

        # Calculate the arguments
        nsamples = len(samples)
        k = empty(nsamples,int32)
        g = empty([nsamples,self.ni],int32)
        for s in range(nsamples):
            k[s] = samples[s].k
            g[s] = samples[s].g

        # Make space for the results
        C = empty([self.ni,self.ni],float)

        # Call the function
        self.libblpa.blpa_cmatrix(self.ni,nsamples,k,g,C)

        return C


    # Calculate a consensus clustering for a set of samples.  Use
    # pre-computed consensus matrix if provided.
    def consensus(self,samples,kvalue=0,cmatrix=None):
        # Ensure MCMC library is loaded
        self._ensure_mcmc_loaded()

        # Calculate the arguments
        nsamples = len(samples)
        k = empty(nsamples,int32)
        g = empty([nsamples,self.ni],int32)
        for s in range(nsamples):
            k[s] = samples[s].k
            g[s] = samples[s].g

        # Call the function
        if cmatrix is None:
            s = self.libblpa.blpa_consensus(self.ni,nsamples,k,g,kvalue)
        else:
            s = self.libblpa.blpa_consensus_pre(self.ni,nsamples,k,g,kvalue,
                                                cmatrix)

        return samples[s]


    # Calculate average mutual information between components and slots
    # for a set of samples
    def mi(self,samples):
        # Ensure MCMC library is loaded
        self._ensure_mcmc_loaded()

        # Calculate the arguments
        nsamples = len(samples)
        k = empty(nsamples,int32)
        g = empty([nsamples,self.ni],int32)
        h = empty([nsamples,self.ni,self.nj],int32)
        for s in range(nsamples):
            k[s] = samples[s].k
            g[s] = samples[s].g
            h[s] = samples[s].h

        # Make space for the answer
        I = empty(self.nj,float)

        # Call the function
        self.libblpa.blpa_mi(self.ni,self.nj,self.nt,nsamples,k,g,h,I)

        return I


    # Estimate the theta parameters from a state
    def esttheta(self,sample,tolerance=DEFAULT_TOLERANCE):

        # Make space for the answer
        th = empty([sample.k,self.nj,self.tdim],float)

        # Call the function
        self.libblpa.blpa_theta(self.ni,self.nj,self.nt,self.tdim,self.phi,
                                tolerance,sample.k,sample.g,th)

        return th


# Child class to perform LPA using the Bernstein basis with fixed degree
class LPA_Bernstein(LPA):

    # Constructor
    def __init__(self,x,d):

        # Compute the phi parameters
        ni,nj = x.shape
        phi = empty([ni,nj,d+1],float)
        for t in range(d+1): phi[:,:,t] = beta.pdf(x,t+1,d-t+1)

        # Set up the nt[] array
        nt = (d+1)*ones(nj,int32)

        # Call the constructor for the parent class
        super().__init__(phi,nt)


# Child class to perform LPA using the gamma basis
class LPA_Gamma(LPA):

    # Constructor
    def __init__(self,x,d):

        # Compute the phi parameters
        ni,nj = x.shape
        phi = empty([ni,nj,d+1],float)
        for t in range(d+1): phi[:,:,t] = gamma.pdf(x,t+1,scale=1/(d+1))

        # Set up the nt[] array
        nt = (d+1)*ones(nj,int32)

        # Call the constructor for the parent class
        super().__init__(phi,nt)
