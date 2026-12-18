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
	public static void GetHashMatches(HashSet<String> anagrams, String messageHash) {
		String[] Anagrams = anagrams.toArray(new String[anagrams.size()]);
		anagrams.clear();
		
		ExecutorService executor = Executors.newFixedThreadPool(Main.threads);
		var results = new ArrayList<Future<ArrayList<String>>>();
		
		for (int t=0;t<Main.threads;t++) {
			int thread = t;
			var runner = new Callable<ArrayList<String>>() {
				public ArrayList<String> call() {
					var matches = new ArrayList<String>();
					for (int j=thread; j<Anagrams.length; j+= Main.threads) {
						var s = Anagrams[j];
						if(GetHash(s).equals(messageHash)) matches.add(s);
					}
					return matches;	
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
				anagrams.addAll(result.get());
			} catch (Exception e) {}
		}
	}
}
