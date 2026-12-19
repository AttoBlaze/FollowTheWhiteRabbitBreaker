import java.io.BufferedReader;
import java.io.FileReader;
import java.math.BigInteger;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.concurrent.Future;
import java.util.function.Predicate;

public class TrustPilotMD5 {
	private static ArrayList<Future<PermutationResults>> results = new ArrayList<Future<PermutationResults>>();
	private static long startTime;
	

	public static void Perform() {

		//read words file to find possible anagram words
		startTime = System.nanoTime();
		var wordList = WordGathering.Perform();
		System.out.println("Added " + wordList.length + " possible words in "+(float)((System.nanoTime()-startTime)/1000)/1000+"ms");
		
		System.out.println("\nEasy hash (3 words):");
		CompleteTest(x -> x==3, wordList, Main.Easy);
		
		System.out.println("\nMedium hash (3 words):");
		CompleteTest(x -> x==3, wordList, Main.Medium);

		System.out.println("\nHard hash (4 words):");
		CompleteTest(x -> x==4, wordList, Main.Hard);
	}
	
	private static void CompleteTest(Predicate<Integer> countConstriction, String[] wordsRaw, String messageHash) {
		//set stuff up
        var anagramsFound = new HashSet<String>();
        results.clear();
        startTime = System.nanoTime();
        
        //gather words and setup
		var filteredWords = WordGathering.FilterWordsByLength(wordsRaw);
		var words = WordGathering.ConvertWordMappingToArray(filteredWords);
		var factorizations = WordGathering.CalculateFactorizations(words);
		var wordLengths = WordGathering.GetWordLengths(filteredWords);
		for (var length : filteredWords.keySet()) {
			WordGathering.SortByFactorizations(words[length],factorizations[length]);
		}
		
        //get all anagrams impartial to order, make their permutations, and check their hashes
		anagramsFound = AnagramFinding.FindAnagrams(wordLengths, countConstriction, words, factorizations, WordGathering.anagramFactorization, results, messageHash);
		String hashMatches = "";
		for (String i:anagramsFound) hashMatches+=i+", ";
		if (anagramsFound.size()>0) hashMatches = hashMatches.substring(0,hashMatches.length()-2);
		System.out.print(
			AnagramFinding.GetTotalTests(results)+" combinations checked in "+
			(float)((System.nanoTime()-startTime)/1000000)/1000
			+"s, of which "
			+AnagramFinding.GetTotalFound(results)+ " candidates were found, creating an additional "+
			+AnagramFinding.GetTotalPerms(results)+ " permutations, of which "
			+AnagramFinding.GetFinishedResultsAmount(results) + " hash matches were identified, resulting in "
			+anagramsFound.size()+" permutations matching the hash (the whole process taking "+(float)((System.nanoTime()-startTime)/1000000)/1000+"s):\n"
			+"[ "+hashMatches+" ]\n\n"
		);
	}
	
	//prints the number of combinations (amount of unique anagrams impartial to word order) checked, time, and matches (anagrams) found.
	public static void PrintTests(int matches, int totalVariations) {
		System.out.println(
			AnagramFinding.GetTotalTests(results) + " combinations checked in "+
			(float)((System.nanoTime()-startTime)/1000000)/1000+"s ("+
			AnagramFinding.GetTotalFound(results)+" anagrams found, "+
			AnagramFinding.GetTotalPerms(results)+" permutations) ("+
			+totalVariations+" word length combinations to check, "+
			AnagramFinding.GetFinishedResultsAmount(results)+" matches found)"
		);
	}
	
	//gets the sum of a list of longs (normally the amount of tests performed)
	public static long GetSum(ArrayList<Long> longs) {
		long result = 0;
		for (long l:longs) result+=l;
		return result;
	}
}