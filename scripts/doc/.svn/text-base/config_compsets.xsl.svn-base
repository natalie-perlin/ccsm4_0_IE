<?xml version="1.0" encoding="ISO-8859-1"?>
<!-- Edited by XMLSpy® -->
<xsl:stylesheet version="1.0" xmlns:xsl="http://www.w3.org/1999/XSL/Transform">
<xsl:output method="html" version="1.0" encoding="UTF-8" indent="yes"/>

<xsl:template match="/">
  <html>
  <body>
  <h2>Component Sets</h2>
    <table border="1">
      <tr bgcolor="#9acd32">
        <th align="left">Short Name</th>
        <th align="left">Name</th>
        <th align="left">Description</th>
        <th align="left">ATM</th>
        <th align="left">LND</th>
        <th align="left">ICE</th>
        <th align="left">OCN</th>
        <th align="left">GLC</th>
        <th align="left">Status</th>
      </tr>
      <xsl:for-each select="config_compset/compset">
      <tr>
        <td><xsl:value-of select="@SHORTNAME"/></td>
        <td><xsl:value-of select="@NAME"/></td>
        <td><xsl:value-of select="@DESC"/></td>
        <td><xsl:value-of select="@COMP_ATM"/></td> 
        <td><xsl:value-of select="@COMP_LND"/></td> 
        <td><xsl:value-of select="@COMP_ICE"/></td> 
        <td><xsl:value-of select="@COMP_OCN"/></td> 
        <td><xsl:value-of select="@COMP_GLC"/></td> 
      </tr>
      </xsl:for-each>
    </table>
  </body>
  </html>
</xsl:template>
</xsl:stylesheet>
