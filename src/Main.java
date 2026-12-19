import java.util.ArrayList;

public class Main {
	/*
	 * This code is literally unreadable but its fast asf so have at you
	 * 
	 * First, words are found by checking if they contain more of each letter than the anagram has
	 * Then, all the different ways you can achieve the length of the anagram by adding specific words lengths are found (coinchange)
	 * Then, all distinct permutations of sentences (aka. sentences impartial to word order) are tested to see if they are anagrams
	 * Checking if something is an anagram is done by assigning a prime to each letter and getting the prime factorization product of all words and checking if it is the same as the anagram factorization
	 * Then, all possible permutations (aka all possible anagrams) are made by permutating every distinct permutation.
	 * Lastly, all anagrams are checked to see if their hash is the same as the specified hash.
	 * This is all run on multiple threads to optimize.
	 * 
	 * */

	public static final int threads = 16;
	public static final int statusInterval = 10000;
	public static String anagramString = "poultry outwits ants";
	public static String Easy = 	"e4820b45d2277f3844eac66c903e84be",
						  Medium = 	"23170acc097c24edb98fc5488ab033fe",
						  Hard = 	"665e5bcb0c20062fe8abaaf4628bb154";

	public static void main(String[] args) {
		TrustPilotMD5.Perform();
	}

	//swaps two elements
	public static void Swap(int[] elements, int index1, int index2) {
		var temp = elements[index1];
		elements[index1] = elements[index2];
		elements[index2] = temp;
	}
	public static void Swap(String[] elements, int index1, int index2) {
		var temp = elements[index1];
		elements[index1] = elements[index2];
		elements[index2] = temp;
	}
}
