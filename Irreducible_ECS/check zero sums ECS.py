import cmath

def fmt(z):
    return f"({z.real:.2e} + {z.imag:.2e}j)"

def check_zero_sums(m,n,pows):
    

    z = cmath.exp(2j * cmath.pi / m)

    sums = []      # <— store ALL sums + subsets here
    count=0 #  zero sum count
    found=0
    
    for mask in range(1, 1 << n):      # skip empty subset
        total = 0
        subset = []
        for i in range(n):
            if mask & (1 << i):
                total += z ** pows[i]
                subset.append(pows[i])

        # store the result of this subset
        sums.append((subset, total))   # <— **THIS STORES EVERYTHING**
        print(f"Sum: {fmt(total)} with subset: {subset}")
        # check for zero sum
        if abs(total) < 1e-9:
            count= count+1
            print(f"Zero sum with subset: {subset}")
            if len(subset)==n and count==1:
                found = 1
    
    if count==0:
        print("There are no zero-sums")
    elif count==1:
        print(f"There is {count} zero-sum")
    else:
        print(f"There are {count} zero-sums")
    if found:
        print("The cover might be irreducible ")

def main():
    print("Input the cover's lcm:")
    m = int(input())

    print("\nInput the cover's number of singletons:")
    n = int(input())

    pows = []
    print("\nInput the singletons:")
    for i in range(n):
        pows.append(int(input()))
    
    check_zero_sums(m,n,pows)
    
main()
