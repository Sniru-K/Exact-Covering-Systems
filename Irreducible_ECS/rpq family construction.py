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
        ### print(f"Sum: {fmt(total)} with subset: {subset}")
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

def r_p_q_ECS(r, p, q):
    ECS = []
    
    ECS.append([0,p*q])
    
    for k in range(1,p):
        ECS.append([r*k,r*p])
    
    for k in range(1,r*q):
        if k%r!=0 and k%q!=0:
            ECS.append([k,r*q])
            
    for k in range(1,q):
        ECS.append([r*p*k,r*p*q])
    
    for m in range(1,r):
        for k in range(1,p):
            b = (r*k+m*p)%(r*p)
            a = (q*b)%(r*p*q)
            ECS.append([a,r*p*q])
        
    return ECS

def verify_ecs(m, ecs):
    """
    Sanity check: return True iff every element of [0, m) is covered
    by exactly one (a_i, n_i) pair in `ecs`. Used to double-check
    witnesses coming out of find_one_ecs_for_moduli.
    """
    cover_count = [0] * m
    for a, n in ecs:
        x = a
        while x < m:
            cover_count[x] += 1
            x += n
    return all(c == 1 for c in cover_count)

def main():
    print("Input the first prime:")
    r = int(input())

    print("\nInput the second prime:")
    p = int(input())

    print("\nInput the third prime:")
    q = int(input())
    
    ECS = r_p_q_ECS(r, p, q)
    print(f"{ECS}")  
    
    #flag = verify_ecs(r*p*q, ECS)
    #print (f"{flag}")
    
    #if flag:
    #    c = 0
    #    res = []
    #    for a, n in ECS:
    #        if n == r*p*q:
    #            c += 1 
    #            res.append(a)
    #    check_zero_sums(r*p*q, c, res)
    
main()