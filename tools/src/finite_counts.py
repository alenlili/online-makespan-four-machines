"""Count and quotient the normalized four-machine game. No large power is formed."""
from dataclasses import dataclass
from math import comb, factorial
from finite_scale import Game, State


def ordered_bound(length, least, greatest):
    """Upper bound for weakly decreasing nonnegative tuples in a sum range."""
    if length <= 0 or least < 0 or least > greatest:
        raise ValueError("invalid sum interval")
    shift = length*(length+1)//2
    return (comb(greatest+shift, length)-comb(least+shift-1, length))//factorial(length)


def canonical(state):
    return State(tuple(sorted(state.loads)),state.top) if state is not None else None


def order(state):
    return sorted(range(4),key=state.loads.__getitem__) if state is not None else list(range(4))


def to_physical(play):
    def decide(state,x):
        return order(state)[play[canonical(state),x]]
    return decide


def to_labeled(forced):
    """Return a lazy view of ranked moves for use with Realize."""
    class Table:
        def __getitem__(self,state):
            return forced[canonical(state)]
    return Table()


class SortedGame(Game):
    @property
    def rounds(self):
        return 1+ordered_bound(4,max(0,self.N-3),2*self.N-1)*ordered_bound(self.k,0,2*self.N-1)

    def step(self,state,x,j):
        score,raw,scale=super().step(state,x,j)
        return score,canonical(raw),scale


@dataclass(frozen=True)
class Bounds:
    N:int
    K:int
    moves:int
    exponent:int  # maximum job length K*2**exponent
    @property
    def height_bits(self):
        return self.K.bit_length()+self.exponent


def bounds(k):
    g=SortedGame.standard(k)
    n=g.rounds
    return Bounds(g.N,g.K,n,((16*k+1).bit_length()-1)*(n-2))


if __name__=="__main__":
    import sys
    for k in map(int,sys.argv[1:] or [2,4,10,100,1000]):
        b=bounds(k)
        print("k",k,"length bits old/new",Game.standard(k).rounds.bit_length(),
              b.moves.bit_length(),"bits for the height exponent",b.exponent.bit_length())
        if k<=4:
            print("n",b.moves,"H",b.K,"*2^",b.exponent)
