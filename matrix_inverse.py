#!/usr/bin/env python3
"""Matrix inverse via Gauss-Jordan elimination."""
import sys
def inverse(A):
    n=len(A);aug=[A[i][:]+[1 if i==j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        pivot=max(range(col,n),key=lambda r:abs(aug[r][col]))
        aug[col],aug[pivot]=aug[pivot],aug[col]
        if abs(aug[col][col])<1e-12: return None
        scale=aug[col][col]
        aug[col]=[x/scale for x in aug[col]]
        for row in range(n):
            if row!=col:
                factor=aug[row][col]
                aug[row]=[aug[row][j]-factor*aug[col][j] for j in range(2*n)]
    return [row[n:] for row in aug]
def matmul(A,B):
    n=len(A)
    return [[sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
def main():
    A=[[2,1,1],[4,3,3],[8,7,9]]
    inv=inverse(A)
    if inv:
        print("A =");[print(f"  {r}") for r in A]
        print("A⁻¹ =");[print(f"  [{', '.join(f'{x:.4f}' for x in r)}]") for r in inv]
        I=matmul(A,inv)
        print("A·A⁻¹ =");[print(f"  [{', '.join(f'{x:.4f}' for x in r)}]") for r in I]
if __name__=="__main__": main()
