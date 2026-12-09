import math

def is_prime(n):
    if n <= 1:
        return False

    for i in range(2, math.isqrt(n) + 1):
        if n % i == 0:
            return False

    return True


def Par_p_Of_m(p, m):
    if m == 0:
        return 1
    
    Arr = [0] * m
    Arr[0] = 1

    x = 2
    while x <= m:
        if x % p == 0:
            Arr[x-1] = Arr[x-2] + Arr[x//p-1]
        else:
            Arr[x-1] = Arr[x-2]

        x += 1

    return Arr[m-1]


def main():
    p = int(input("Input a prime number: "))

    while not is_prime(p):
        p = int(input("Input a PRIME number: "))

    raw = input("Input a positive integer m: ")

    try:
        m = int(raw)
    except ValueError:
        print(f"'{raw}' is not an integer.")
        return

    if m <= 0:
        print("m must be a positive integer.")
        return

    print(f"The number of different types of p-ary trees (p = {p}) of height {m} is {Par_p_Of_m(p, m-1)}")


main()