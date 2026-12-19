
# Hey!

Originally, i created this program during high school, and got to optimizing away until i couldnt think of more to do.\
Then i uploaded it to github here.

Upon returning to it now in Dec/2026, ive manage to cut down the runtime such that on my machine, the first 2 challenges (the medium and easy challenge) can together be finished within ~100ms.

The hard challenge is fully calculated within 1.7s on my machine, but i should note that it actually finds its first collision in closer to ~0.2s. If i was lazy, i could theoretically cut off execution at that point,
but i dont think of that as a satisfying time save. So, take of that what you will; The program runs in about ~2s total, but is technically capable of finishing in ~0.3s.

I wont get into the exact weeds of my specific idea of implementation, but it boils down to the following:

1. filtering the word list for plausible words in the anagram
2. only ever trying to combine words that together add up to the correct total anagram length
3. only ever looking for anagrams impartial to word order, then afterwards checking the permutations for hash matches
4. avoiding trying to create the anagram if it no longer is plausible by its factorization
5. using binary search to cut down on the amount of combinations needing to be checked when adding the final word to a candidate anagram, and to get an upper bound of the valid word factorizations
6. using multithreading to look for combinations
7. checking the validity of any given anagram by using prime factorization; each letter is assigned a prime, and the divisibility of the anagrams factorization can then be used to check any given anagram being created

The methods dont make much sense without context, but i dont feel like really trying to improve readability.

Again, this code is pretty hard to navigate; i did clean it up somewhat upon returning, but it was always just made to test myself in optimization. If you want to have a crack at making it better, be my absolute guest;
id love to know what more there could be done.

Otherwise; trustpilot, can i get employed now?
