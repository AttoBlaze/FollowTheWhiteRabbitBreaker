import java.util.ArrayList;

public class CandidatesBundle {
    public ArrayList<Integer> indexes;
    public ArrayList<Long> candidates;
    public int wordLength;
    public CandidatesBundle parent;
    public CandidatesBundle(CandidatesBundle parent, int wordLength, ArrayList<Long> candidates, ArrayList<Integer> indexes) {
        this.wordLength = wordLength;
        this.indexes = indexes;
        this.candidates = candidates;
        this.parent = parent;
    }
}
