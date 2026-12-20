/*
 * The MIT License
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */
package htsjdk.tribble.gff;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;

import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import htsjdk.HtsjdkTest;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.RuntimeIOException;
import htsjdk.tribble.AbstractFeatureReader;
import htsjdk.tribble.TestUtils;
import htsjdk.tribble.TribbleException;
import htsjdk.tribble.readers.LineIterator;

/**
 * Test for GTF Writer
 * Author Pierre Lindenbaum (+ copilot.glicid.fr for some parts)
 * inspired from Gff3WriterTest.java
 */

public class GtfWriterTest extends HtsjdkTest {
    private final static String DATA_DIR  = TestUtils.DATA_DIR + "/gff/";
    private final Path gencode47_gzipped  = Paths.get(DATA_DIR + "gencode.v47.annotation.gtf.gz");
    private final Path gencode47_PCSK9    = Paths.get(DATA_DIR + "gencode.v47.PCSK9.gtf");
    private final Path ucsc_genpred_PCSK9 = Paths.get(DATA_DIR + "hg38.refGene.PCSK9.gtf");//ucsc syntax

    @DataProvider(name = "gtfSource")
    public Object[][] gtfSource() {
        return new Object[][] {{gencode47_gzipped}, {gencode47_PCSK9}, {ucsc_genpred_PCSK9}};
    }

    @Test(dataProvider = "gtfSource")
    public void testRoundTrip(final Path path) {

        final List<String> comments1 = new ArrayList<>();
        final Set<Gff3Feature> features1 = readFromFile(path, comments1);

        // write out to temp files (one gzipped, on not)
        try {
            int n;
            final Path tmpDir =  IOUtil.getDefaultTmpDirPath();
            Files.createDirectories(tmpDir);
            final Path tempFile = IOUtil.newTempPath("gtfWriter",".gtf", new Path[] {tmpDir});
            final Path tempFileGzip = IOUtil.newTempPath("gtfWriter",".gtf.gz", new Path[] {tmpDir});

            n = writeToFile(tempFile, comments1, features1);
            Assert.assertEquals(n, features1.size());
            n = writeToFile(tempFileGzip, comments1, features1);
            Assert.assertEquals(n, features1.size());

            // read temp files back in

            Assert.assertTrue(isGZipped(tempFileGzip));
            final List<String> comments2 = new ArrayList<>();
            final Set<Gff3Feature> features2 = readFromFile(tempFileGzip, comments2);
            Assert.assertEquals(features1.size(), features2.size());


            final List<String> comments3 = new ArrayList<>();
            final Set<Gff3Feature> features3 = readFromFile(tempFile, comments3);
            Assert.assertEquals(features1.size(), features3.size());

            Assert.assertEquals(features1, features2);
            Assert.assertEquals(features1, features3);

            Assert.assertEquals(comments1, comments2);
            Assert.assertEquals(comments1, comments3);
        } catch (final IOException ex) {
            throw new TribbleException("Error creating temp files", ex);
        }
    }

    private int writeToFile(final Path path, final List<String> comments,
            final Set<Gff3Feature> features) {
        int n = 0;
        try (final AbstractGxxWriter writer = AbstractGxxWriter.openWithFileExtension(path)) {
            Assert.assertTrue(writer instanceof GtfWriter);
            for (final String comment : comments) {
                writer.addComment(comment);
            }

            for (final Gff3Feature feature : features) {
                writer.addFeature(feature);
                n++;
            }
            return n;
        } catch (final IOException ex) {
            throw new TribbleException("Error writing to file " + path, ex);
        }
    }

    private Set<Gff3Feature> readFromFile(final Path path, List<String> commentsStore) {
        final GtfCodec codec = new GtfCodec();
        final Set<Gff3Feature> features = new LinkedHashSet<>();
        try (final AbstractFeatureReader<Gff3Feature, LineIterator> reader = AbstractFeatureReader
                .getFeatureReader(path.toAbsolutePath().toString(), null, codec, false)) {
            for (final Gff3Feature feature : reader.iterator()) {
                features.add(feature);
            }

            commentsStore.addAll(codec.getCommentTexts());
        } catch (final IOException ex) {
            throw new TribbleException("Error reading gtf file " + path);
        }
        System.err.println("###ICIB " + features.size());
        return features;
    }

    @DataProvider(name = "encodeStringDataProvider")
    public Object[][] encodeStringDataProvider() {
        return new Object[][] {{"%", "%25"}, {";", "%3B"}, {"=", "%3D"}, {"&", "%26"}, {",", "%2C"},
                {" ", " "}, {"qwertyuiopasdfghjklzxcvbnmQWERTYUIOPASDFGHJKLZXCVBNM ",
                        "qwertyuiopasdfghjklzxcvbnmQWERTYUIOPASDFGHJKLZXCVBNM "} // these should
                                                                                 // remain unchanged
        };
    }

    @Test(dataProvider = "encodeStringDataProvider")
    public void testEncodeString(final String decoded, final String expectedEncoded) {
        final String encoded = GtfWriter.encodeString(decoded);
        Assert.assertEquals(encoded, expectedEncoded);
    }

    private static boolean isGZipped(final Path f) {
       try(InputStream in=new BufferedInputStream(Files.newInputStream(f),100)) {
    	   return IOUtil.isGZIPInputStream(in);
       }
      catch(IOException err) {
    	  throw new RuntimeIOException(err);
      }
    }
}
