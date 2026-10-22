"""Analytic examples separating the candidate cut families."""
import numpy as np
from .model import BilevelProblem


def coupled_tent():
    """Follower min u, u>=max(x,1-x), 0<=v<=1.

    Leader: u<=1, v<=x, 2v<=u, x in [0,1]; objective min x/4-v.
    HPR and x-only value hull give -3/8; true optimum is -1/4.
    Joint response map yields v<=(1+x)/4, closing this gap.
    """
    return BilevelProblem(
        A=[[-1], [1], [0], [0]],
        B=[[1, 0], [1, 0], [0, 1], [0, -1]],
        b=[0, 1, 0, -1], d=[1, 0], x_lower=[0], x_upper=[1],
        C=[[0, 1, 0], [-1, 0, 1], [0, -1, 2]], h=[1, 0, 0],
        c=[.25, 0, -1], name='coupled_tent')


def absolute_coupling():
    """Follower min t>=x, 0<=t,s<=1; upper s>=abs(x).

    Joint map T_t=(x+s)/2,T_s=s gives t<=(x+s)/2.
    Root x-only envelope t<=(x+1)/2 is strictly weaker at (0,.4,0).
    """
    return BilevelProblem(
        A=[[-1], [0], [0], [0], [0]],
        B=[[1, 0], [1, 0], [-1, 0], [0, 1], [0, -1]],
        b=[0, 0, -1, 0, -1], d=[1, 0], x_lower=[-1], x_upper=[1],
        C=[[1, 0, -1], [-1, 0, -1]], h=[0, 0],
        c=[0, -1, 0.5], name='absolute_coupling')


def policy_infeasibility():
    """Complete recourse on a square, but no affine x-only feasible policy.

    Follower min y with max(0,x1+x2-1)<=y<=min(x1,x2).
    The four corner responses are 0,0,0,1; affine interpolation impossible.
    Identity T=y is a feasible joint map; box value envelope exists.
    """
    return BilevelProblem(
        A=[[0, 0], [-1, -1], [1, 0], [0, 1]],
        B=[[1], [1], [-1], [-1]], b=[0, -1, 0, 0], d=[1],
        x_lower=[0, 0], x_upper=[1, 1], C=np.zeros((0, 3)), h=[],
        c=[0, 0, -1], name='no_affine_x_policy')


def xor_response():
    """Value envelope beats every affine response map at one interior point.

    Follower min t>=0 with |x1+x2|-1-t <= w <= 1+t-|x1-x2|.
    x in [-1,1]^2, upper t<=1. Value phi=0 everywhere, but no affine
    response map over this P cuts z=(0,0,0,1). Corner feasibility forces
    the average alternative t to be at least 1. P is bounded.
    """
    return BilevelProblem(
        A=[[0, 0], [-1, -1], [1, 1], [-1, 1], [1, -1]],
        B=[[0, 1], [1, 1], [1, 1], [-1, 1], [-1, 1]],
        b=[0, -1, -1, -1, -1], d=[0, 1],
        x_lower=[-1, -1], x_upper=[1, 1],
        C=[[0, 0, 0, 1]], h=[1], c=[0, 0, 0, -1], name='xor_response')
