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
	public static int GetHashedPermutationsOfMatch(String candidate, String messageHash, HashSet<String> matches) {
		if (Hashing.GetHash(candidate).equals(messageHash)) matches.add(candidate);
		String[] words = candidate.split(" ");

		//get all permutations of combinations of words
		int[] indexes = new int[words.length];
		String temp;
		int i=0;
		while (i<words.length) {
			if (indexes[i] < i) {
				Main.Swap(words, i % 2 == 0 ?  0: indexes[i], i);
				//add permutation
				temp = String.join(" ",words);
				if (Hashing.GetHash(temp).equals(messageHash)) matches.add(temp);
				
				indexes[i]++;
				i=0;
			}
			else {
				indexes[i] = 0;
				i++;
			}
		}
		return Factorial(words.length);
	}

	private static int Factorial(int n) {
		int result = 1;
		for (int i=1;i<=n;i++) {
			result *= i;
		}
		return result;
	}
}
