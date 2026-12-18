import java.math.BigInteger;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;

public class Hashing {
	//gets the MD5 hash of a string
	public static String GetHash(String s) {
		String result = "";
		try {
			MessageDigest md = MessageDigest.getInstance("MD5");
			md.update(s.getBytes());
			result = new BigInteger(1,md.digest()).toString(16);
		} 
		catch (Exception e) {e.printStackTrace();}
		
		return result;
	}
	
	//filters out all strings whose hash is not the same as the message hash
	public static void GetHashedPermutationsOfMatch(HashSet<String> matches, String messageHash) {
		String[] MATCHES = new String[matches.size()];
		matches.toArray(MATCHES);
		matches.clear();
		ExecutorService executor = Executors.newFixedThreadPool(Main.threads);
		var results = new ArrayList<Future<HashSet<String>>>();
		
		for (int t=0;t<Main.threads;t++) {
			int thread = t;
			var runner = new Callable<HashSet<String>>() {
				public HashSet<String> call() {
					var permutations = new HashSet<String>();
					for (int j=thread; j<MATCHES.length; j+= Main.threads) {
						var match = MATCHES[j];
						if (Hashing.GetHash(match).equals(messageHash)) permutations.add(match);
						String[] words = match.split(" ");
			
						//get all permutations of combinations of words
						int[] indexes = new int[words.length];
						String temp;
						int i=0;
						while (i<words.length) {
							if (indexes[i] < i) {
								Main.Swap(words, i % 2 == 0 ?  0: indexes[i], i);
								//add permutation
								temp = String.join(" ",words);
								if (Hashing.GetHash(temp).equals(messageHash)) permutations.add(temp);
								
								indexes[i]++;
								i=0;
							}
							else {
								indexes[i] = 0;
								i++;
							}
						}
					}
					return permutations;	
				}
			};
			results.add(executor.submit(runner));
		}
		
		//await threads termination
		executor.shutdown();
		try {
			executor.awaitTermination(99999, TimeUnit.SECONDS);
		} catch (Exception e) {}
		
		//add new permutations
		for(var result : results) {
			try {
				matches.addAll(result.get());
			} catch (Exception e) {}
		}
    }
}
